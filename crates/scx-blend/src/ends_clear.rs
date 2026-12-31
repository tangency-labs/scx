// Written for solidcorex. Apache-2.0.
//! Whether the two ends of an open chain stay clear of each other between the blend's rails
//! (issue 3094).
//!
//! An end face that turns away from the edge is carried on over it, into the part, and the blend
//! ends on what is carried on. A curved one can reach the blend's other end there and come back,
//! short of the outer rail. Each rail then has its length and each end its cut, but the blend is in
//! two pieces, and one face bounded by both cuts crosses itself.
//!
//! The same happens at a joint inside the chain where the next face lies on another surface. The
//! face stops at the section there, and a cut that crosses the section leaves it in two pieces.
//!
//! On both rails the ends stand in the chain's order, so a cut that crosses another end does it at
//! two places at least, and between two of them it is on that end's other side. Which side of an end a
//! point of the blend is on is read in the blend's own surface: across the end, square to the surface's
//! normal there, which turns with the surface along the end. A direction in space tells it only where
//! the surface doesn't turn.
//!
//! Between two places where they meet a cut stays on one side. That side is read where the cut leaves
//! the end and where it comes back to it, at the first point past the end by more than the search tells
//! apart: a decision at the working allowance of `17/16` of `tol`, half the resolution. All the way
//! before it is shown to lie within that of the end, and where it isn't, the side is not told. Further
//! off the surface may have turned away, and a point stands on the one side in space and on the other
//! along the surface. Where the surface's normals at that near point and at the end beside it part by
//! more than about 45 degrees, the side is not told either. That compares the two places, and says
//! nothing of the surface between them.
//!
//! A refusal needs the side on the rails and a stretch between two meetings on the other, read from
//! either end of the two. Where a side is not told, whether the two ends of a stretch don't agree or a
//! reading fails, nothing is said, and the blend is built and checked as it is without this reading.
//!
//! Where the ends stay clear, the face carried on can still pass the other end beside the blend
//! ([`beside`]).
//!
//! Two flat end faces cannot cross. Their planes meet along a line. A cut lies in the triangle of
//! the edge's end and the ends of the two rails, and where these three are on one side of the line,
//! so is the cut.

mod beside;

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_curve::{Curve, Curve2, CurveError, Foot, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::geom::{BlendFace, FaceEnd, GeomError, Rib};

/// The numbers of a curve read for one unit of work.
const BLOCK: usize = 64;

/// How far apart, in `tol`, the pieces of one end may stand where they follow each other: a traced
/// piece ends as near as it was traced.
const LINK: f64 = 100.0;

/// The most stretches a way is parted in to find where it leaves an end.
const STEPS: u32 = 4096;

/// How much further than `tol`, in `tol`, a way may stand off an end and still count as on it.
const SLACK: f64 = 1.0 / 16.0;

/// The least cosine between the surface's normals at a point and at the end beside it: they part by
/// about 45 degrees at most.
const TURNED: f64 = 0.7;

/// The faces whose ends are listed for one unit of work.
const FACES: usize = 8;

/// The curves of one end listed for one unit of work.
const RIBS: usize = 16;

/// A stretch of a curve on a face, and that face.
#[derive(Debug, Clone, Copy)]
struct Piece<'a> {
    curve: &'a Curve,
    over: Extent1d,
    on: On<'a>,
}

/// The face a curve lies on, for its normal.
#[derive(Debug, Clone, Copy)]
enum On<'a> {
    /// A blend's surface, with the curve on it by the same parameter.
    Blend(&'a Surface, &'a Curve2),
    /// A face of the body, or its surface carried on.
    Body(&'a Brep, FaceId),
}

impl On<'_> {
    /// Whether two ends are on one surface.
    fn one_as(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Blend(a, _), Self::Blend(b, _)) => a == b,
            (Self::Body(a, f), Self::Body(b, g)) => core::ptr::eq(*a, *b) && f == g,
            _ => false,
        }
    }
}

/// Refuses the faces of an open chain with a blend of size `size` mm where an end with a curved cut
/// crosses another end between the rails, or its end face passes the other end beside them.
///
/// The ends are told by their kind. `faces` holds the pieces of the roll-ons after all others, and
/// a face's ends stand along its own edge, so neither says which are the chain's.
///
/// The size that fits is not named here: `geom::passes_over` reads it from the end face that is
/// carried on, as it does for a rail that never meets that face.
///
/// # Errors
///
/// [`GeomError::EndsCross`], [`GeomError::Exhausted`] and [`GeomError::Stopped`].
// perf: a net at an end is read for a plane. A box test for each end with a curved cut against the
// chain's other end and its joints, and a search for where two curves meet only where the boxes do
pub(crate) fn check(
    body: &Brep,
    (faces, size): (&[BlendFace], f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    stop.check()?;
    budget.charge(1 + (faces.len() / FACES) as u64)?;
    let mut ends: Vec<(&BlendFace, Vec<Piece<'_>>, &FaceEnd)> = Vec::with_capacity(2 * faces.len());
    for face in faces {
        for end in &face.ends {
            budget.charge((end.rib_count() / RIBS) as u64)?;
            let ribs = end.last_ribs();
            if !ribs.is_empty() {
                let own = ribs.into_iter().map(|rib| piece(face, rib)).collect();
                ends.push((face, own, end));
            }
        }
    }
    let refused = |edge: EdgeId| GeomError::EndsCross {
        edge,
        left: 0.0,
        size,
        fits: 0.0,
    };
    let mut any = false;
    for (i, (face, own, end)) in ends.iter().enumerate() {
        budget.charge((own.len() / RIBS) as u64)?;
        let mut bulges = false;
        for (over, _) in end.cuts() {
            bulges = bulges || curved(body, over, tol, budget, stop)?;
        }
        if !bulges {
            continue;
        }
        any = true;
        let around = boxed(own, budget, stop)?;
        let mut crossed = false;
        for (j, (_, other, _)) in ends.iter().enumerate() {
            crossed = crossed
                || (i != j
                    && near(&around, &boxed(other, budget, stop)?, tol)
                    && crosses(own, other, tol, budget, stop)?);
        }
        if !crossed {
            for [a, b] in joints(faces, &around, tol, budget, stop)? {
                // the section as either face has it
                crossed = crossed
                    || (crosses(own, &[a], tol, budget, stop)?
                        && crosses(own, &[b], tol, budget, stop)?);
            }
        }
        if crossed {
            return Err(refused(face.lead()));
        }
    }
    if any && let Some(edge) = beside::passes(body, faces, tol, budget, stop)? {
        return Err(refused(edge));
    }
    Ok(())
}

fn piece<'a>(face: &'a BlendFace, rib: &'a Rib) -> Piece<'a> {
    Piece {
        curve: &rib.curve,
        over: rib.over,
        on: On::Blend(&face.surface, &rib.on_blend),
    }
}

/// Whether an end face is curved. A net proved flat over its face is a plane here too, so that the
/// same part answers alike on either.
fn curved(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    match body.face(face).map(Face::surface) {
        Some(Surface::Plane(_)) | None => Ok(false),
        Some(Surface::Nurbs(_)) => {
            let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
                return Ok(true);
            };
            Ok(crate::flat::plane_bound(body, face, acc, budget, stop)?.is_none())
        }
        Some(_) => Ok(true),
    }
}

/// The sections two of `faces` share whose surfaces part there, of those near the box `around` a
/// cut, each as either face has it. Where the two lie on one surface they become one face, and the cut
/// may run over the section between them.
fn joints<'a>(
    faces: &'a [BlendFace],
    around: &Point3<Ivl>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[Piece<'a>; 2]>, GeomError> {
    stop.check()?;
    budget.charge((faces.len() / FACES) as u64)?;
    let mut sections: Vec<(&BlendFace, &Rib)> = vec![];
    for face in faces {
        for (end, group) in face.ends.iter().zip(&face.surface_group) {
            if let FaceEnd::Join { rib, .. } | FaceEnd::Seam { rib, .. } = end
                && group.is_none()
                && near(around, &boxed(&[piece(face, rib)], budget, stop)?, tol)
            {
                sections.push((face, rib));
            }
        }
    }
    let mut out = vec![];
    for (i, &(face, rib)) in sections.iter().enumerate() {
        for &(other, shared) in sections.iter().skip(i + 1) {
            stop.check()?;
            budget.charge(1)?;
            if !core::ptr::eq(face, other)
                && part(face, other, around)
                && one_section(
                    (&rib.curve, rib.over),
                    (&shared.curve, shared.over),
                    tol,
                    budget,
                    stop,
                )?
            {
                out.push([piece(face, rib), piece(other, shared)]);
            }
        }
    }
    Ok(out)
}

/// Whether two curves are one section: they end at the same two points, in either order, and are proved
/// to stay within the resolution of each other all the way between. Two sections that share their ends
/// alone may bow apart, or one may have a bump.
fn one_section(
    a: (&Curve, Extent1d),
    b: (&Curve, Extent1d),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let [s, t] = [a, b].map(|(_, over)| [over.min(), over.max()]);
    let near = |x: f64, y: f64| a.0.point(x).distance(b.0.point(y)) <= tol;
    for [y, z] in [t, [t[1], t[0]]] {
        if !(near(s[0], y) && near(s[1], z)) {
            continue;
        }
        // a proof found from one of them holds for both, and one not found shows nothing
        let mut held = |one: &Curve, two: &Curve, from: [f64; 2], to: [f64; 2]| {
            along_it(one, two, from, to, 2.0 * tol, budget, stop)
        };
        if held(a.0, b.0, [s[0], y], [s[1], z])? || held(b.0, a.0, [y, s[0]], [z, s[1]])? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `one` is proved to stay within `radius` of `two` between two pairs of their parameters, `from`
/// and `to`, that of `one` first in each.
fn along_it(
    one: &Curve,
    two: &Curve,
    from: [f64; 2],
    to: [f64; 2],
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    match one.proved_along_paid(two, from, to, radius, budget, stop) {
        Ok(held) => Ok(held),
        Err(CurveError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(GeomError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The nearest point of `curve` over `over` to `p`; `None` where the curve doesn't tell it.
fn foot(
    curve: &Curve,
    over: Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, GeomError> {
    let read = curve
        .invert_within(p, Some(&over), budget, stop)
        .and_then(|inv| curve.foot_within_metered(&over, p, inv, budget, stop));
    match read {
        Ok(foot) => Ok(Some(foot)),
        Err(CurveError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(GeomError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the surfaces of two faces that meet part from each other in the box `around` a cut. Not
/// told of a net beside a plane or another net, which may hold one another ([`crate::made_merge`]).
fn part(a: &BlendFace, b: &BlendFace, around: &Point3<Ivl>) -> bool {
    match (&a.surface, &b.surface) {
        (a, b) if a == b => false,
        (Surface::Plane(_), Surface::Plane(_)) => {
            let [lo, hi] = [|x: Ivl| x.lo, |x: Ivl| x.hi]
                .map(|side| Point3::new(side(around.x), side(around.y), side(around.z)));
            !Extent3d::from_corners(lo, hi).is_some_and(|over| {
                crate::own_splits::rounding(&over).is_some_and(|near| {
                    scx_surface::same_surface(&a.surface, &b.surface, &over, near)
                })
            })
        }
        (Surface::Plane(_) | Surface::Nurbs(_), Surface::Plane(_) | Surface::Nurbs(_)) => false,
        _ => true,
    }
}

/// The box round `pieces`, paid for by the numbers their curves hold.
fn boxed(pieces: &[Piece<'_>], budget: &mut Budget, stop: &Stop) -> Result<Point3<Ivl>, GeomError> {
    let none = Ivl {
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
    };
    let mut all = Point3::new(none, none, none);
    let join = |a: Ivl, b: Ivl| Ivl {
        lo: a.lo.min(b.lo),
        hi: a.hi.max(b.hi),
    };
    for Piece { curve, over, .. } in pieces {
        stop.check()?;
        let held = match curve {
            Curve::Nurbs(n) => n.knots().len(),
            _ => 0,
        };
        budget.charge(1 + (held / BLOCK) as u64)?;
        let b = curve.enclose_over(over.min(), over.max());
        all = Point3::new(join(all.x, b.x), join(all.y, b.y), join(all.z, b.z));
    }
    Ok(all)
}

/// Whether two boxes come within `tol` of each other.
fn near(p: &Point3<Ivl>, q: &Point3<Ivl>, tol: f64) -> bool {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)]
        .into_iter()
        .all(|(p, q)| p.lo <= q.hi + tol && q.lo <= p.hi + tol)
}

/// Whether two ends cross: each is on the other side of the other between two places where they meet
/// than on the rails. It is asked both ways, so it doesn't matter which is which.
///
/// Each is given in its pieces, in order from one rail to the other. Of ends given in another way
/// nothing is said.
fn crosses(
    a: &[Piece<'_>],
    b: &[Piece<'_>],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let (Some(a), Some(b)) = (Course::of(a, tol), Course::of(b, tol)) else {
        return Ok(false);
    };
    Ok(a.goes_over(&b, tol, budget, stop)? && b.goes_over(&a, tol, budget, stop)?)
}

/// Which side of an end a stretch of another is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    /// On the end itself, as near as can be told.
    On,
    /// To its left, seen against the surface's normal, or to its right.
    Told(bool),
    /// It isn't told, or its two ends don't agree.
    Open,
}

impl Side {
    /// Of two stretches, or two points, taken together.
    fn with(self, other: Self) -> Self {
        match (self, other) {
            (Self::On, s) | (s, Self::On) => s,
            (Self::Told(a), Self::Told(b)) if a == b => self,
            _ => Self::Open,
        }
    }
}

/// A place on a course: the piece, and the parameter on it, negated where the piece is run backwards,
/// so that it grows along the course.
type Place = (usize, f64);

/// An end as one course from rail to rail: its pieces in order, each with the parameters where it is
/// entered and left.
struct Course<'a>(Vec<(Piece<'a>, [f64; 2])>);

impl<'a> Course<'a> {
    /// `None` where the pieces do not follow each other, or do so in more than one way: which way each
    /// is run is asked of all the joints together, so the end reads the same from either rail. One piece
    /// alone may be run either way.
    fn of(pieces: &[Piece<'a>], tol: f64) -> Option<Self> {
        let over = |piece: &Piece<'_>, on: bool| {
            let [a, b] = [piece.over.min(), piece.over.max()];
            if on { [a, b] } else { [b, a] }
        };
        // for either way of the piece before, how many ways lead there, 2 for any more, and for each way
        // of a piece the one before it is run
        let mut ways = [1_u8; 2];
        let mut before: Vec<[usize; 2]> = Vec::with_capacity(pieces.len());
        for (a, b) in pieces.iter().zip(pieces.iter().skip(1)) {
            let mut next = [0_u8; 2];
            let mut from = [0_usize; 2];
            for ((next, from), on) in next.iter_mut().zip(&mut from).zip([true, false]) {
                let start = b.curve.point(over(b, on)[0]);
                for (k, (ways, on)) in ways.into_iter().zip([true, false]).enumerate() {
                    let near = a.curve.point(over(a, on)[1]).distance(start) <= LINK * tol;
                    if ways > 0 && near {
                        *next = (*next + ways).min(2);
                        *from = k;
                    }
                }
            }
            ways = next;
            before.push(from);
        }
        let mut k = match (pieces.len(), ways) {
            (1, _) | (_, [1, 0]) => 0,
            (_, [0, 1]) => 1,
            _ => return None,
        };
        let mut out = Vec::with_capacity(pieces.len());
        for (i, piece) in pieces.iter().enumerate().rev() {
            out.push((*piece, over(piece, k == 0)));
            if let Some(from) = i.checked_sub(1).and_then(|i| before.get(i)) {
                k = from.get(k).copied()?;
            }
        }
        out.reverse();
        Some(Self(out))
    }

    /// Where it starts and where it stops, on the two rails.
    fn rails(&self) -> Option<[Place; 2]> {
        let ((_, a), (_, b)) = (self.0.first()?, self.0.last()?);
        Some([(0, along(*a, a[0])), (self.0.len() - 1, along(*b, b[1]))])
    }

    /// Where it meets `other`, by piece and parameter, both ends of a stretch they share. Nothing of
    /// two curves the search does not take.
    fn places(
        &self,
        other: &Self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Place>, GeomError> {
        let mut at = vec![];
        for (i, (a, ts)) in self.0.iter().enumerate() {
            let on = |t: f64| (i, along(*ts, t));
            for (b, _) in &other.0 {
                let met = match (a.curve).meetings(a.over, b.curve, b.over, tol, budget, stop) {
                    Ok(met) => met,
                    Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                    Err(_) => continue,
                };
                for meeting in &met.meets {
                    match meeting {
                        Meeting::Point { t: [t, _], .. } => at.push(on(*t)),
                        Meeting::Overlap { over: [o, _], .. } => {
                            at.extend([o.min(), o.max()].map(on));
                        }
                    }
                }
            }
        }
        Ok(at)
    }

    /// The way along it between one place and a later one, over the pieces between, from the first of
    /// them `on` or from the later one back.
    fn way(&self, [a, b]: [Place; 2], on: bool) -> Vec<(Piece<'a>, [f64; 2])> {
        let mut way: Vec<_> = (self.0.iter().enumerate())
            .skip(a.0)
            .take_while(move |(i, _)| *i <= b.0)
            .map(move |(i, &(piece, ts))| {
                let from = if i == a.0 { along(ts, a.1) } else { ts[0] };
                let to = if i == b.0 { along(ts, b.1) } else { ts[1] };
                (piece, if on { [from, to] } else { [to, from] })
            })
            .collect();
        if !on {
            way.reverse();
        }
        way
    }

    /// Whether this end is on the other side of `other` between two places where they meet than on the
    /// rails.
    fn goes_over(
        &self,
        other: &Self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        let mut at = self.places(other, tol, budget, stop)?;
        at.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let (Some(&first), Some(&last), Some([start, end])) = (at.first(), at.last(), self.rails())
        else {
            return Ok(false);
        };
        if at.len() < 2 {
            return Ok(false);
        }
        // off the first place back to the rail, and off the last one on to it
        let before = other.leaves(&self.way([start, first], false), tol, budget, stop)?;
        let after = other.leaves(&self.way([last, end], true), tol, budget, stop)?;
        let rails = match (before, after) {
            (Side::Told(a), Side::Told(b)) if a == b => a,
            (Side::Told(a), Side::On) | (Side::On, Side::Told(a)) => a,
            _ => return Ok(false),
        };
        for (a, b) in at.iter().zip(at.iter().skip(1)) {
            let out = other.leaves(&self.way([*a, *b], true), tol, budget, stop)?;
            if out != Side::Told(!rails) {
                continue;
            }
            if other.leaves(&self.way([*a, *b], false), tol, budget, stop)? == out {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The side `way` leaves this end to, a stretch of another from a place where the two meet: that of
    /// its first point across the end by more than the working allowance, `17/16` of `tol`. [`Side::On`]
    /// where it is shown to have none. This is a decision at that allowance: a way past the end by more
    /// than `tol` and less than that counts as on it.
    ///
    /// The way is parted from its start on, and a stretch is passed only if all of it is shown to stay
    /// within the allowance of the end: by the bounds of the two curves, or because a point of it is nearer
    /// than that by the diameter of the box round the stretch. One whose box has no greater diameter
    /// than the allowance can be past the end on one side only, so a point of it that is tells its side.
    /// [`Side::Open`] where neither is found in [`STEPS`] stretches, or where no number is left between the
    /// parameters of one.
    fn leaves(
        &self,
        way: &[(Piece<'_>, [f64; 2])],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Side, GeomError> {
        // a place where the two meet may itself stand `tol` off the end, on either side
        let tol = (1.0 + SLACK) * tol;
        let mut steps = 0;
        for (piece, [from, to]) in way {
            let mut left = vec![[*from, *to]];
            while let Some([a, b]) = left.pop() {
                steps += 1;
                if steps > STEPS {
                    return Ok(Side::Open);
                }
                if a == b || self.holds(piece.curve, [a, b], tol, budget, stop)? {
                    continue;
                }
                stop.check()?;
                budget.charge(1)?;
                let diameter = {
                    let over = piece.curve.enclose_over(a.min(b), a.max(b));
                    let [x, y, z] = [over.x, over.y, over.z].map(|i| i.hi - i.lo);
                    Vec3::new(x, y, z).length()
                };
                let mid = 0.5 * (a + b);
                if diameter <= tol {
                    let mut all = Side::On;
                    let mut nearest = f64::INFINITY;
                    for t in [a, mid, b] {
                        let (side, off) =
                            self.reads(piece.at(t, budget, stop)?, tol, budget, stop)?;
                        all = all.with(side);
                        nearest = nearest.min(off);
                    }
                    if all != Side::On {
                        return Ok(all);
                    }
                    // every point of the stretch is within the diameter of its box of the one read
                    if nearest + diameter <= tol {
                        continue;
                    }
                }
                if mid == a || mid == b {
                    return Ok(Side::Open);
                }
                left.extend([[mid, b], [a, mid]]);
            }
        }
        Ok(Side::On)
    }

    /// Whether `curve` from one parameter to another is proved to stay within `tol` of this end, of the
    /// one piece nearest both its ends.
    fn holds(
        &self,
        curve: &Curve,
        over: [f64; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        for (piece, _) in &self.0 {
            let mut on = [0.0; 2];
            let mut near = true;
            for (on, t) in on.iter_mut().zip(over) {
                near = near
                    && match foot(piece.curve, piece.over, curve.point(t), budget, stop)? {
                        Some(foot) if foot.distance <= tol => {
                            *on = foot.at;
                            true
                        }
                        _ => false,
                    };
            }
            let [from, to] = [[over[0], on[0]], [over[1], on[1]]];
            if near && along_it(curve, piece.curve, from, to, tol, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The side of this end that `p` is on, a point of the blend beside it: across the end at
    /// the point of it nearest `p`, in the surface there.
    ///
    /// [`Side::Open`] where that point or a direction at it isn't read, where `p` stands off along the
    /// surface's normal or on along the end as far as across it, and where two pieces as near `p` as
    /// they follow each other don't agree, as they may at a corner of the end.
    ///
    /// With it how near the end `p` is.
    fn reads(
        &self,
        (p, own): (Point3, Own<'_>),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Side, f64), GeomError> {
        let mut feet = Vec::with_capacity(self.0.len());
        for &(piece, ts) in &self.0 {
            // a piece that is not read may be the nearest
            let Some(foot) = foot(piece.curve, piece.over, p, budget, stop)? else {
                return Ok((Side::Open, f64::INFINITY));
            };
            if !foot.distance.is_finite() {
                return Ok((Side::Open, f64::INFINITY));
            }
            feet.push((piece, ts, foot));
        }
        let nearest = (feet.iter()).fold(f64::INFINITY, |d, (_, _, f)| d.min(f.distance));
        let mut all = Side::On;
        for (piece, [from, to], foot) in feet {
            if foot.distance > nearest + LINK * tol {
                continue;
            }
            for side in [Approach::Below, Approach::Above] {
                let normal = piece.normal(foot.at, foot.point, side, budget, stop)?;
                all = all.with(piece.side((p, own), (&foot, normal), side, from <= to, tol));
            }
        }
        Ok((all, nearest))
    }
}

/// `t` of a piece run between `from` and `to`, so that it grows the way the piece is run; and back.
fn along([from, to]: [f64; 2], t: f64) -> f64 {
    if from <= to { t } else { -t }
}

/// The face a point is on and its normal there, where it has one.
type Own<'a> = Option<(On<'a>, Vec3)>;

impl<'a> Piece<'a> {
    /// The point at `t`, and the face there.
    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Point3, Own<'a>), GeomError> {
        let p = self.curve.point(t);
        let normal = self.normal(t, p, Approach::Above, budget, stop)?;
        Ok((p, normal.map(|n| (self.on, n))))
    }

    /// The normal of the face at `t`, where the curve has the point `p`, read from the pieces `side` of it.
    fn normal(
        &self,
        t: f64,
        p: Point3,
        side: Approach,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, GeomError> {
        Ok(match self.on {
            On::Blend(surface, on) => {
                let normal = surface.normal(on.point(t), [side; 2]);
                normal.map(scx_num::vector3d::UnitVec3::as_vec)
            }
            On::Body(body, face) => crate::on_edge::outward_at(body, face, p, budget, stop)?,
        })
    }

    /// The side of this piece, run by its parameter where `forward`, that `p` is on, read at `foot`
    /// with the `normal` there from the pieces `side` of it.
    fn side(
        &self,
        (p, own): (Point3, Own<'_>),
        (foot, normal): (&Foot, Option<Vec3>),
        side: Approach,
        forward: bool,
        tol: f64,
    ) -> Side {
        let (Some(dir), Some(normal)) = (self.curve.tangent_dir(foot.at, side), normal) else {
            return Side::Open;
        };
        let dir = dir.as_vec();
        let Some(left) = normal.cross(dir).normalized() else {
            return Side::Open;
        };
        // on the one surface, it must not turn away between the two
        if let Some((_, there)) = own.filter(|(on, _)| on.one_as(&self.on))
            && there.dot(normal) < TURNED
        {
            return Side::Open;
        }
        let off = p - foot.point;
        let across = off.dot(left.as_vec());
        // both ends are traced as near the surface as it is known, so a little off it is nothing
        let up = off.dot(normal).abs();
        let on = off.dot(dir).abs();
        let aside = up > across.abs().max(LINK * tol) || (across.abs() <= tol && on > LINK * tol);
        if aside || !(up + on + across).is_finite() {
            Side::Open
        } else if across.abs() <= tol {
            Side::On
        } else {
            Side::Told((across > 0.0) == forward)
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use super::{Course, On, Piece, Side, crosses, one_section};

    /// A stretch of a curve in the plane `z = 0`.
    type Flat<'a> = (&'a Curve, Extent1d);

    const TOL: f64 = 1e-6;

    fn e(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The circle of radius 2 about `(x, 0)`.
    fn arc(x: f64) -> Curve {
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap())
    }

    /// The line along `y` at `x`.
    fn line(x: f64) -> Curve {
        Curve::Line(Line::new(Point3::new(x, 0.0, 0.0), Vec3::Y).unwrap())
    }

    /// The curve of one span with these poles, in the plane `z = 0`.
    fn span(poles: &[[f64; 2]], weights: Option<Vec<f64>>) -> Curve {
        let degree = poles.len() - 1;
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let poles = (poles.iter().map(|p| [p[0], p[1], 0.0])).collect();
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, weights).unwrap()))
    }

    /// The plane, and a curve on it: the plane's normal is the same wherever it is read.
    fn plane() -> (Surface, Curve2) {
        let on = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        (Surface::Plane(Plane::new(Frame::WORLD)), Curve2::Line(on))
    }

    fn flat<'a>((surface, on): &'a (Surface, Curve2), pieces: &[Flat<'a>]) -> Vec<Piece<'a>> {
        let on = On::Blend(surface, on);
        let piece = |&(curve, over): &Flat<'a>| Piece { curve, over, on };
        pieces.iter().map(piece).collect()
    }

    /// Whether the two ends cross: the same whichever is asked of the other, and whichever way each is
    /// given.
    #[track_caller]
    fn cross(own: &[Piece<'_>], other: &[Piece<'_>]) -> bool {
        cross_at(own, other, TOL)
    }

    #[track_caller]
    fn cross_at(own: &[Piece<'_>], other: &[Piece<'_>], tol: f64) -> bool {
        fn turned<'a>(end: &[Piece<'a>]) -> Vec<Piece<'a>> {
            end.iter().rev().copied().collect()
        }
        let (own_back, other_back) = (turned(own), turned(other));
        let mut said = vec![];
        // a list of one is the same either way
        for own in [own, &own_back].into_iter().take(own.len().min(2)) {
            for other in [other, &other_back].into_iter().take(other.len().min(2)) {
                for (a, b) in [(own, other), (other, own)] {
                    said.push(crosses(a, b, tol, &mut Budget::unlimited(), &Stop::new()).unwrap());
                }
            }
        }
        assert!(said.iter().all(|s| *s == said[0]), "{said:?}");
        said[0]
    }

    fn crossed(own: &[Flat<'_>], other: &[Flat<'_>]) -> bool {
        let on = plane();
        cross(&flat(&on, own), &flat(&on, other))
    }

    /// Whether the arc of radius 2 about the origin, from -60 to 60 degrees, crosses the line at `x`,
    /// each as the end that is read, in one piece or in two. All four agree.
    fn beside(x: f64) -> bool {
        let third = core::f64::consts::FRAC_PI_3;
        let (whole, first, line) = (arc(0.0), arc(0.0), line(x));
        let turn = [(&whole, e(-third, third))];
        let turns = [(&first, e(-third, 0.0)), (&whole, e(0.0, third))];
        let long = [(&line, e(-1.7, 1.7))];
        let said = [
            crossed(&turn, &long),
            crossed(&turns, &long),
            crossed(&long, &turn),
            crossed(&long, &turns),
        ];
        assert!(said.iter().all(|s| *s == said[0]), "{x}: {said:?}");
        said[0]
    }

    #[test]
    fn an_arc_through_a_line_and_back_crosses_it() {
        for x in [1.9, 2.0 - 1e-5, 2.0 - 2e-6] {
            assert!(beside(x), "{x}");
        }
    }

    #[test]
    fn an_arc_that_touches_a_line_or_stays_short_of_it_does_not() {
        for short in [-5e-7, -1e-7, 0.0, 1e-9, 1e-7, 1e-6, 1e-5, 0.1] {
            assert!(!beside(2.0 + short), "{short:e}");
        }
    }

    /// `y = (x^2 - 1)^2 + up` over `x` from -2 to 2 and the line `y = 0`: at `up = 0` it touches the
    /// line twice from above, 1 off it between the two. Lowered, it is past the line at both.
    #[test]
    fn two_touches_from_one_side_are_no_crossing() {
        let wave = |up: f64| {
            let ys = [9.0, -15.0, 59.0 / 3.0, -15.0, 9.0];
            let at = [-2.0, -1.0, 0.0, 1.0, 2.0].into_iter().zip(ys);
            span(&at.map(|(x, y)| [x, y + up]).collect::<Vec<_>>(), None)
        };
        let flat = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
        let flat = [(&flat, e(-3.0, 3.0))];
        for (up, want) in [(0.0, false), (0.1, false), (-0.1, true), (-2.0, true)] {
            let wave = wave(up);
            let wave = [(&wave, e(0.0, 1.0))];
            assert_eq!(crossed(&wave, &flat), want, "{up}");
        }
    }

    /// Pieces on the other end's own line with a piece between them, given or left out: no point of
    /// them is off that line, and of an end with a hole nothing is said.
    #[test]
    fn an_end_in_pieces_is_followed_from_one_to_the_next() {
        let (a, b, c, other) = (line(0.0), line(0.0), line(0.0), line(0.0));
        let other = [(&other, e(-4.0, 4.0))];
        assert!(!crossed(&[(&a, e(-2.0, 0.0)), (&b, e(1.0, 3.0))], &other));
        let whole = [(&a, e(-2.0, 0.0)), (&c, e(0.0, 1.0)), (&b, e(1.0, 3.0))];
        assert!(!crossed(&whole, &other));
        // the piece between runs out past the line and back, and only that one does
        let third = core::f64::consts::FRAC_PI_3;
        let y = 3.0_f64.sqrt();
        let (low, high, out) = (
            span(&[[0.5, -3.0], [1.0, -y]], None),
            span(&[[1.0, y], [0.5, 3.0]], None),
            arc(0.0),
        );
        let bulged = [
            (&low, e(0.0, 1.0)),
            (&out, e(-third, third)),
            (&high, e(0.0, 1.0)),
        ];
        let line = line(1.0);
        assert!(crossed(&bulged, &[(&line, e(-4.0, 4.0))]));
    }

    /// The side of `end` that `p` is on.
    fn side(end: &[Flat<'_>], p: [f64; 2]) -> Side {
        let on = plane();
        let end = Course::of(&flat(&on, end), TOL).unwrap();
        let p = Point3::new(p[0], p[1], 0.0);
        (end.reads((p, None), TOL, &mut Budget::unlimited(), &Stop::new()))
            .unwrap()
            .0
    }

    /// A point that is no number has no distance read, from any curve: it is on no side.
    #[test]
    fn a_distance_that_is_not_read_puts_no_point_on_a_side() {
        let net = span(
            &[[0.0, -1.0], [0.0, 0.0], [0.0, 1.0]],
            Some(vec![1.0, 0.8, 1.0]),
        );
        for (end, over) in [(line(0.0), e(-1.0, 1.0)), (net, e(0.0, 1.0))] {
            let end = [(&end, over)];
            assert_eq!(side(&end, [0.5, 0.2]), Side::Told(false));
            assert_eq!(side(&end, [-0.5, 0.2]), Side::Told(true));
            assert_eq!(side(&end, [0.5e-6, 0.2]), Side::On);
            assert_eq!(side(&end, [f64::NAN, 0.2]), Side::Open);
        }
    }

    /// An end that doubles back, an S on its side: a point beside the stretch between its folds is on
    /// the side of the points it can be reached from, though the end runs the other way there.
    #[test]
    fn a_point_in_a_fold_is_on_its_own_side() {
        let fold = span(&[[0.0, -1.0], [9.0, 2.0], [-9.0, -2.0], [0.0, 1.0]], None);
        let end = [(&fold, e(0.0, 1.0))];
        for right in [[5.0, 0.0], [0.0, 0.1]] {
            assert_eq!(side(&end, right), Side::Told(false), "{right:?}");
        }
        for left in [[-4.0, 0.0], [0.0, -0.1]] {
            assert_eq!(side(&end, left), Side::Told(true), "{left:?}");
        }
    }

    /// The product of two polynomials by their coefficients, the constant one first.
    fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        out
    }

    /// The curve of one span whose coordinates are these polynomials over 0 to 1.
    fn spun<const N: usize>(by: &[Vec<f64>; N]) -> Arc<NurbsCurve<N>> {
        let degree = by.iter().map(Vec::len).max().unwrap() - 1;
        let whole = |n: usize| f64::from(u32::try_from(n).unwrap());
        let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * whole(n - i) / whole(i + 1));
        let pole = |i: usize| {
            by.each_ref().map(|a| {
                let terms = a.iter().enumerate().take(i + 1);
                terms
                    .map(|(j, a)| a * choose(i, j) / choose(degree, j))
                    .sum()
            })
        };
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let knots = KnotVector::new(degree, knots).unwrap();
        let poles = (0..=degree).map(pole).collect();
        Arc::new(NurbsCurve::new(knots, poles, None).unwrap())
    }

    /// Review 1414M's: the surface `(x, (x^2 - k) v, v)` turns along its line `v = 0`, one end. The
    /// other is the curve `v = (x^2 - 1)^2` on it, which touches the line twice and stays on its side,
    /// or `v = x^2 - 1`, which crosses it and comes back. With `k = 1.5` the way from the line to the
    /// curve that touches turns round between the touches, and the way to the one that crosses doesn't.
    #[test]
    fn a_side_is_read_in_a_surface_that_turns() {
        let x = [-2.0, 4.0];
        for k in [1.5, -0.5, 0.0, 0.9, 5.0] {
            // x^2 over -2 to 2 has the poles 4, -4 and 4
            let points = [(-2.0, 4.0), (0.0, -4.0), (2.0, 4.0)]
                .iter()
                .flat_map(|&(x, xx)| [-12.0, 12.0].map(|v| [x, (xx - k) * v, v]))
                .collect();
            let ku = KnotVector::new(2, vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0]).unwrap();
            let kv = KnotVector::new(1, vec![-12.0, -12.0, 12.0, 12.0]).unwrap();
            let net = Net::new(3, 2, points).unwrap();
            let face = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
            let long = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
            let (_, on) = plane();
            let line = [Piece {
                curve: &long,
                over: e(-2.0, 2.0),
                on: On::Blend(&face, &on),
            }];
            let less = |by: f64| {
                let mut xx = times(&x, &x);
                xx[0] -= by;
                xx
            };
            let once = less(1.0);
            for (v, want) in [(times(&once, &once), false), (once, true)] {
                let curve = Curve::Nurbs(spun(&[x.to_vec(), times(&less(k), &v), v.clone()]));
                let on = Curve2::Nurbs(spun(&[x.to_vec(), v]));
                let turn = [Piece {
                    curve: &curve,
                    over: e(0.0, 1.0),
                    on: On::Blend(&face, &on),
                }];
                assert_eq!(cross(&turn, &line), want, "k {k}");
            }
        }
    }

    /// Review 1415K's: `S(x, v) = (x, v - c v^2, (v - v^2) / 10)`, which turns back across its line
    /// `v = 0`. The curve `v = (x^2 - 1)^2` touches that line twice and stays on its side, and between
    /// the touches it stands on the line's other side in space where `c` is 7 or more. The curve
    /// `v = (x^2 - 1) / 10` crosses it and comes back.
    #[test]
    fn a_side_is_read_beside_the_end_where_the_surface_folds_further_off() {
        let x = [-1.02, 2.04];
        for c in [0.2, 4.0, 7.0, 10.0, 100.0] {
            // v over -0.2 to 1.1, whose square has the pole -0.22 between
            let points = [-1.02, 1.02]
                .iter()
                .flat_map(|&x| {
                    [(-0.2, 0.04), (0.45, -0.22), (1.1, 1.21)]
                        .map(|(v, vv)| [x, v - c * vv, 0.1 * (v - vv)])
                })
                .collect();
            let ku = KnotVector::new(1, vec![-1.02, -1.02, 1.02, 1.02]).unwrap();
            let kv = KnotVector::new(2, vec![-0.2, -0.2, -0.2, 1.1, 1.1, 1.1]).unwrap();
            let net = Net::new(2, 3, points).unwrap();
            let face = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
            let long = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
            let (_, on) = plane();
            let line = [Piece {
                curve: &long,
                over: e(-1.02, 1.02),
                on: On::Blend(&face, &on),
            }];
            let mut once = times(&x, &x);
            once[0] -= 1.0;
            let small: Vec<f64> = once.iter().map(|a| 0.1 * a).collect();
            for (v, want) in [(times(&once, &once), false), (small, true)] {
                let vv = times(&v, &v);
                let less = |by: f64, all: f64| -> Vec<f64> {
                    let v = v.iter().copied().chain(core::iter::repeat(0.0));
                    v.zip(&vv).map(|(v, vv)| all * (v - by * vv)).collect()
                };
                let curve = Curve::Nurbs(spun(&[x.to_vec(), less(c, 1.0), less(1.0, 0.1)]));
                let on = Curve2::Nurbs(spun(&[x.to_vec(), v.clone()]));
                let turn = [Piece {
                    curve: &curve,
                    over: e(0.0, 1.0),
                    on: On::Blend(&face, &on),
                }];
                for tol in [1e-6, 5e-6] {
                    assert_eq!(cross_at(&turn, &line, tol), want, "c {c}, {tol:e}");
                }
            }
        }
    }

    /// Review 1416C's: a line in three pieces, the middle one about as long as pieces that follow each other
    /// may stand apart, so that from one rail either end of it follows and from the other one does.
    #[test]
    fn a_short_piece_is_run_the_same_way_from_either_rail() {
        let third = core::f64::consts::FRAC_PI_3;
        let (t, bow) = (5e-6, arc(0.0));
        for long in [50.0, 99.8, 99.99, 100.01, 101.0, 1000.0] {
            let from = -1.0 + long * t;
            let lines = [line(1.9), line(1.9), line(1.9)];
            let over = [e(-1.7, -1.0), e(-1.0, from), e(from + 0.5 * t, 1.7)];
            let pieces: Vec<Flat<'_>> = lines.iter().zip(over).collect();
            let on = plane();
            let got = cross_at(
                &flat(&on, &[(&bow, e(-third, third))]),
                &flat(&on, &pieces),
                t,
            );
            // told as soon as one of the two joints tells it
            assert_eq!(got, long > 99.5, "{long}");
        }
    }

    /// Review 1416C's: one parabola, past a line by a little more than can be told, read alike at the seven
    /// speeds tried here.
    #[test]
    fn a_curve_is_read_alike_at_these_speeds() {
        let (t, w) = (5e-6, 0.0035);
        let flat_line = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
        let line = [(&flat_line, e(-0.02, 0.02))];
        let on = plane();
        for (past, want) in [
            (0.5, false),
            (0.9, false),
            (1.08, true),
            (1.5, true),
            (40.0, true),
        ] {
            let h = past * t;
            let p = 0.02 * 0.02 * h / (w * w);
            for k in [0.0625, 0.25, 1.0, 2.0, 4.0, 8.0, 16.0] {
                let poles = [[-0.02, p - h], [0.0, -p - h], [0.02, p - h]];
                let wave = span(&poles, Some(vec![1.0, k, k * k]));
                let wave = [(&wave, e(0.0, 1.0))];
                let got = cross_at(&flat(&on, &wave), &flat(&on, &line), t);
                assert_eq!(got, want, "{past} {k}");
            }
        }
    }

    /// The side a way along the curve of these poles and knots, over all of it, leaves the x axis to from
    /// its start and from its end.
    fn leaves_the_axis(degree: usize, knots: &[f64], poles: &[(f64, f64)], tol: f64) -> [Side; 2] {
        let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
        let over = [knots.knots()[0], *knots.knots().last().unwrap()];
        let poles = poles.iter().map(|&(x, y)| [x, y, 0.0]).collect();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
        let axis = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
        let on = plane();
        let end = Course::of(&flat(&on, &[(&axis, e(-0.02, 0.02))]), tol).unwrap();
        let piece = flat(&on, &[(&curve, e(over[0], over[1]))])[0];
        [over, [over[1], over[0]]].map(|over| {
            (end.leaves(
                &[(piece, over)],
                tol,
                &mut Budget::unlimited(),
                &Stop::new(),
            ))
            .unwrap()
        })
    }

    /// Review 1417F's: a way that runs along the end and is past it by a hair more than what counts as on
    /// it, over a stretch far shorter than that. It is found wherever on the stretch the peak stands.
    #[test]
    fn a_peak_shorter_than_the_tolerance_is_not_passed() {
        let t = 5e-6;
        for high in [1.0, 1.06, 1.0635, 1.068, 1.3] {
            for k in 1..32 {
                let b = 0.5 + 0.007_812_5 * f64::from(k) / 32.0;
                let at = 2.0 + 0.031_25 * f64::from(k) / 32.0;
                for (peak, x) in [(b, 2.015_625), (b, at)] {
                    let knots = [0.0, 0.0, 0.5, peak, 0.507_812_5, 0.75, 1.0, 1.0];
                    for up in [1.0, -1.0] {
                        let poles = [
                            (0.0, 0.0),
                            (2.0, 1.04),
                            (x, high),
                            (2.031_25, 1.04),
                            (3.0, 1.04),
                            (4.0, 0.0),
                        ]
                        .map(|(x, y)| (x * t, up * y * t));
                        let want = if high < 1.0625 {
                            Side::On
                        } else {
                            Side::Told(up > 0.0)
                        };
                        let got = leaves_the_axis(1, &knots, &poles, t);
                        assert_eq!(got, [want; 2], "{high} {peak} {x} {up}");
                    }
                }
            }
        }
    }

    /// Review 1417F's: a dip two hundred times as deep as can be told, on a curve whose parameters have few
    /// numbers or none between them. It is found or not told, and never passed.
    #[test]
    fn a_dip_between_two_neighbouring_parameters_is_not_passed() {
        let t = 5e-6;
        let poles = [(-0.01, 0.0), (0.0, -0.002), (0.01, 0.0)];
        let mut next = 0.5_f64;
        for ulps in 0..12 {
            next = next.next_up();
            let got = leaves_the_axis(2, &[0.5, 0.5, 0.5, next, next, next], &poles, t);
            if ulps == 0 {
                assert_eq!(got, [Side::Open; 2]);
            }
            for side in got {
                assert!(
                    matches!(side, Side::Open | Side::Told(false)),
                    "{ulps} {side:?}"
                );
            }
        }
        for b in [0.75, 0.500_000_000_000_001, 0.500_000_1] {
            let got = leaves_the_axis(2, &[0.5, 0.5, 0.5, b, b, b], &poles, t);
            // a few numbers between them don't show the first of the dip
            assert!(got.iter().all(|s| *s != Side::On), "{b} {got:?}");
            if b != 0.500_000_000_000_001 {
                assert_eq!(got, [Side::Told(false); 2], "{b}");
            }
        }
    }

    /// Review 1415K's: a line, and a line with a bump between two of the points a reader may ask. They
    /// are one section only where the bump is less than can be told, whichever is asked of the other.
    #[test]
    fn a_section_with_a_bump_is_another() {
        let flat = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
        for at in [[0.45, 0.5, 0.55], [0.501, 0.54, 0.57], [0.01, 0.02, 0.03]] {
            for (high, want) in [(5e-7, true), (4e-5, false), (0.01, false)] {
                let knots = vec![0.0, 0.0, at[0], at[1], at[2], 1.0, 1.0];
                let poles = [
                    (0.0, 0.0),
                    (at[0], 0.0),
                    (at[1], high),
                    (at[2], 0.0),
                    (1.0, 0.0),
                ];
                let poles = poles.iter().map(|&(x, y)| [x, y, 0.0]).collect();
                let knots = KnotVector::new(1, knots).unwrap();
                let bump = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
                let (a, b) = ((&flat, e(0.0, 1.0)), (&bump, e(0.0, 1.0)));
                for (a, b) in [(a, b), (b, a)] {
                    let got = one_section(a, b, 5e-6, &mut Budget::unlimited(), &Stop::new());
                    assert_eq!(got.unwrap(), want, "{at:?} {high:e}");
                }
            }
        }
    }

    /// Two sections with the same ends that bow apart are two, and one given twice is one, whichever way
    /// it runs.
    #[test]
    fn two_sections_with_the_same_ends_are_told_apart() {
        let y = 3.0_f64.sqrt();
        let third = core::f64::consts::FRAC_PI_3;
        let one = |a: (&Curve, Extent1d), b: (&Curve, Extent1d)| {
            one_section(a, b, TOL, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let (bow, chord) = (arc(0.0), line(1.0));
        // the same arc as a net, run the other way
        let net = span(
            &[[1.0, y], [4.0, 0.0], [1.0, -y]],
            Some(vec![1.0, 0.5, 1.0]),
        );
        let (bow, chord, net) = (
            (&bow, e(-third, third)),
            (&chord, e(-y, y)),
            (&net, e(0.0, 1.0)),
        );
        assert!(one(bow, bow) && one(bow, net) && one(net, bow));
        assert!(!one(bow, chord) && !one(chord, bow) && !one(chord, net));
    }
}
