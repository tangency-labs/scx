// Written for solidcorex. Apache-2.0.
//! Where a path, a chain of curves, meets a plane: a meeting at a joint once, two real
//! meetings near it twice (PF6342).
//!
//! **The reading.** Each curve's events against the plane (its roots, turning points, interior
//! knots and ends, [`super::isolate`]'s own) stand in one list along the path, the two ends of a
//! joint as one place. Between neighbours of one curve the height above the plane is monotone. A
//! run of near places is one stretch of the path within the tolerance of the plane, read whole:
//!
//! - each stretch on the plane, to rounding, and each change of the height's sign is one zero;
//! - two zeros in a row are two meetings, unless the path from the one to the other is one smooth
//!   curve: then the turn between them stands for both, one touch, as it does on one curve;
//! - between two corners with no zero, a smooth turn nearer the plane than both is one touch;
//! - a run with none of these is one touch or crossing, by the sides it joins, at its nearest
//!   place: a corner just short of the plane.
//!
//! So an end within the tolerance never stands beside the root it repeats, a joint on the
//! plane counts once, and the two roots of a corner past the plane are both kept, however
//! close. [`super::intersect_curve`] puts a curved run's root at the curve's end where the run
//! holds one; here it stands at the root, as the end may be a joint.
//!
//! **Rounding.** Each place carries the rounding of its own height ([`Off`]): of the coordinates
//! that gave it there, each by its share in the plane's normal. What the path does elsewhere, and
//! how large a coordinate along the plane is, does not count. Where a corner's side of the plane
//! is within that and roots farther apart than the zone stand on either side of it, the answer is
//! [`SurfaceError::Undecided`]. Places of one law share the largest rounding of it, no others.
//!
//! **Corners** ([`joint`]). At a joint, and at a curve's own interior knot, the one-sided
//! directions are compared to the rounding of what gave them. A jump past that is a corner. One
//! within it runs on; where such jumps could stand for the turn between two zeros, whether it is
//! smooth is not decided, and that is the answer ([`SurfaceError::Undecided`]).
//!
//! **Lying in the plane** ([`leg`]). A stretch within the zone between two corners, or that the
//! laws on its two sides ([`law`]: a line, a conic, a spline span's polynomial) would have left had
//! they gone on, is an overlap, and is not stepped across: what the path does on its two sides is
//! read apart. All of it is compared by length along the path, and a cut within one law is no
//! place at all, so cutting a curve changes nothing. Neighbouring legs whose diameter together is
//! within the zone ([`size`]) are a place, not a length, and are read with the run they lie in.
//!
//! The pin (`solidcore_ops::curve::piece_plane_crossings`) solves each curve alone and drops a
//! hit within the zone of any earlier one, which also drops the second root of a shallow
//! corner and of a path that comes back (docs/12 `close-plane-crossings-of-a-path-merged`).

use core::fmt;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use joint::Through;
use law::Work;
use size::Segment;

use super::{Contact, Event, Kind, Path, TAU, Target, in_order, inner_events, nurbs_curve};
use crate::error::SurfaceError;
use crate::plane::Plane;
use crate::surface::Surface;

mod joint;
mod law;
mod leg;
mod size;

/// What a [`PathPoint`] stands on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MeetBy {
    /// A root: the path passes through the plane there.
    Root,
    /// A turning point of the height above the plane, within the tolerance of it.
    Turn,
    /// A joint of two curves on the plane, or within the tolerance of it with no root or turn
    /// beside it that it could stand for.
    Joint,
    /// An end of a curve that no other continues, within the tolerance of the plane.
    End,
}

/// An isolated meeting of a path with a plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PathPoint {
    /// The curve, by its place in the path. A joint is its first curve's end, the joint that
    /// closes the path the start of the first curve; where a gap leaves that end out of the
    /// tolerance, the joint is the other curve's end.
    pub piece: usize,
    /// The curve's parameter.
    pub t: f64,
    /// The curve's point at `t`.
    pub point: Point3,
    /// Whether the path stands on the plane's two sides before and after the point, or on one. It is
    /// the net crossing of a stretch within the tolerance that the path goes through smoothly, not
    /// a count of its roots: a curve that wavers through the plane there, with three roots, crosses
    /// once, and the other two are not told.
    pub contact: Contact,
    /// What the point stands on.
    pub by: MeetBy,
    /// Whether the stretch within the tolerance of the plane that holds the point reaches the
    /// curve's start and its end.
    pub reaches: [bool; 2],
}

/// One meeting of a path with a plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PathPlaneMeet {
    /// An isolated point.
    Point(PathPoint),
    /// A leg of the path lies in the plane, within the tolerance; this is the part of it on one
    /// curve, over `t`.
    Overlap {
        /// The curve, by its place in the path.
        piece: usize,
        /// The curve's parameters there.
        t: Extent1d,
    },
}

impl PathPlaneMeet {
    /// What orders the meetings along the path.
    const fn place(&self) -> (usize, f64) {
        match self {
            Self::Point(p) => (p.piece, p.t),
            Self::Overlap { piece, t } => (*piece, t.min()),
        }
    }
}

/// A curve of the path could not be read against the plane.
#[derive(Clone, Debug, PartialEq)]
pub struct PathPlaneError {
    /// The curve, by its place in the path.
    pub piece: usize,
    /// Why.
    pub source: SurfaceError,
}

impl PathPlaneError {
    /// The kind of the cause.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.source.kind()
    }
}

impl fmt::Display for PathPlaneError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "curve {} of the path: {}", self.piece, self.source)
    }
}

impl std::error::Error for PathPlaneError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.source)
    }
}

/// Every meeting of the path `pieces` (each a curve over its extent) with `plane`, within
/// `res.zone()`.
///
/// - **Order.** The meetings are in the path's order: by the curve's place in `pieces`, then by
///   `t`.
/// - **Direction.** The path runs through each curve from its extent's start to its end, `t`
///   rising. A curve run the other way is given as the curve that is so directed.
/// - **Joints.** Two neighbours are joined where the first ends within the zone of the second's
///   start; with a gap they are read apart. The last is joined to the first by the same test
///   (one closed curve to itself). A meeting at a joint is told once, as the end of its first
///   curve; one at the joint that closes the path is told at the path's start, so it comes
///   first. Where a gap leaves the end so named out of the zone, the other end is told. A root or turn beside that joint but not on it keeps its own curve and `t`.
/// - **No length.** A curve of no length, or a path that is one point, is read like any other:
///   within the zone it is one point, off the plane nothing.
///
/// The plane is unbounded. A conic's extent of a turn or more is the one turn from its start.
///
/// # Errors
///
/// [`PathPlaneError`] with the curve and [`super::intersect_curve`]'s refusal of it: a kind of
/// curve that is not read, a root that cannot be certified at the resolution
/// ([`SurfaceError::Undecided`]), a corner between two roots, or its side of the plane, that
/// rounding hides (the same),
/// `budget` run out or `stop` set. No partial answer is given.
pub fn path_plane_meets(
    pieces: &[(&Curve, Extent1d)],
    plane: &Plane,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PathPlaneMeet>, PathPlaneError> {
    let surface = Surface::Plane(*plane);
    let Some(target) = Target::of(&surface) else {
        return Ok(Vec::new());
    };
    let tol = res.zone().mm();
    let mut read = Vec::with_capacity(pieces.len());
    for (piece, &(c, e)) in pieces.iter().enumerate() {
        read.push(
            ReadPiece::of(c, e, &surface, &target, tol, budget, stop)
                .map_err(|source| PathPlaneError { piece, source })?,
        );
    }
    let joined: Vec<bool> = read
        .iter()
        .zip(read.iter().cycle().skip(1))
        .map(|(a, b)| a.ends[1].distance(b.ends[0]) <= tol)
        .collect();
    let path = Reading {
        read: &read,
        joined: &joined,
        target: &target,
        tol,
    };
    let mut meets = Vec::new();
    let mut held = Held::new(read.len());
    let mut work = Work { budget, stop };
    for mut part in path.parts() {
        let whose = part.first().map_or(0, |p| p.told().piece);
        path.share(&mut part, &mut work)
            .map_err(|source| PathPlaneError {
                piece: whose,
                source,
            })?;
        for run in runs(&part) {
            path.meets_of(&run, &mut held, &mut meets, &mut work)?;
        }
    }
    meets.sort_by(|a, b| {
        let ((i, s), (j, t)) = (a.place(), b.place());
        i.cmp(&j).then(s.total_cmp(&t))
    });
    Ok(meets)
}

/// One curve of the path and its events.
struct ReadPiece<'a> {
    curve: &'a Curve,
    /// The curve's points at its two ends.
    ends: [Point3; 2],
    extent: Extent1d,
    events: Vec<Event>,
}

impl<'a> ReadPiece<'a> {
    fn of(
        curve: &'a Curve,
        extent: Extent1d,
        surface: &Surface,
        target: &Target,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        let (extent, events) = match (curve, Path::of(curve, &extent)) {
            (_, Some(path)) => {
                let lo = extent.min();
                // A full turn is read from its seam to its seam: its ends are a joint.
                let extent = if path.closed {
                    Extent1d::new(lo, lo + TAU).unwrap_or(extent)
                } else {
                    extent
                };
                let mut events = Vec::with_capacity(16);
                inner_events(curve, &path, target, tol, budget, stop, &mut events)?;
                in_order(&mut events);
                for t in [extent.min(), extent.max()] {
                    events.push(Event::new(curve, target, t, Kind::End, tol));
                }
                (extent, events)
            }
            (Curve::Nurbs(n), None) => {
                let r = nurbs_curve::read(n, curve, &extent, surface, target, tol, budget, stop)?;
                (extent, r.events)
            }
            (_, None) => return Err(SurfaceError::NurbsIntersection),
        };
        // The two ends bound the rest, also where a root or turn has an end's parameter and
        // where the extent has no length.
        let (ends, mut events): (Vec<Event>, Vec<Event>) =
            events.into_iter().partition(|e| e.kind == Kind::End);
        if let (Some(a), Some(b)) = (ends.first(), ends.last()) {
            events.insert(0, *a);
            events.push(*b);
        }
        Ok(Self {
            curve,
            ends: [curve.point(extent.min()), curve.point(extent.max())],
            extent,
            events,
        })
    }

    /// The rounding of the curve's point at `t`: of the coordinates that give it there.
    fn off(&self, target: &Target, t: f64) -> Off {
        let size = match (Path::of(self.curve, &self.extent), self.curve) {
            (Some(path), _) => law::rounding(&path.kind, t.abs()),
            (None, Curve::Nurbs(n)) => {
                nurbs_curve::size_at(n, &self.extent, t, self.curve.point(t))
            }
            _ => Vec3::default(),
        };
        Off::of(target, size)
    }

    /// Whether the curve is straight between two of its places.
    fn straight(&self) -> bool {
        match self.curve {
            Curve::Line(_) => true,
            Curve::Nurbs(n) => n.degree() == 1,
            _ => false,
        }
    }

    /// The curve's length from `from` to `to`, no less than it is.
    fn travel(&self, from: f64, to: f64) -> f64 {
        if from == to {
            return 0.0;
        }
        Extent1d::new(from.min(to), from.max(to))
            .and_then(|e| self.curve.length_bracket(e, f64::MAX).ok())
            .map_or(f64::INFINITY, |l| l.upper)
    }

    /// How far the curve's events stand from its start, at most.
    fn reach(&self) -> f64 {
        self.events
            .iter()
            .map(|e| self.curve.point(e.t).distance(self.ends[0]))
            .fold(0.0, f64::max)
    }
}

/// The rounding of a point.
#[derive(Clone, Copy, Debug, Default)]
struct Off {
    /// Of its height above the plane.
    height: f64,
    /// Of the point.
    point: f64,
}

impl Off {
    /// Of a point that coordinates as large as `size` give: `64 eps` of them and, in the height,
    /// of the plane's origin's, each by its share in the normal. A component of the normal that is
    /// not zero is itself rounded, as a unit vector's is: `2 eps`. One that is zero gives nothing.
    fn of(target: &Target, size: Vec3) -> Self {
        const ROUNDING: f64 = 64.0 * f64::EPSILON;
        let (n, o) = (target.axes.z, target.axes.o);
        let share = |n: f64, size: f64, o: f64| {
            if n == 0.0 {
                0.0
            } else {
                (n.abs() + 1.0 / 32.0) * (size + o.abs())
            }
        };
        let height = share(n.x, size.x, o.x) + share(n.y, size.y, o.y) + share(n.z, size.z, o.z);
        Self {
            height: ROUNDING * height,
            point: ROUNDING * size.max_dimension(),
        }
    }

    const fn max(self, o: Self) -> Self {
        Self {
            height: self.height.max(o.height),
            point: self.point.max(o.point),
        }
    }
}

/// One curve's event, or one of its ends, against the plane.
#[derive(Clone, Copy)]
struct Spot {
    piece: usize,
    t: f64,
    kind: Kind,
    /// The height above the plane.
    height: f64,
    off: Off,
    near: bool,
}

/// A place on the path: an event of one curve, or a joint of two, whose ends are both near the
/// plane or both not. A joint whose gap leaves one end near and one not is two places.
#[derive(Clone, Copy)]
struct Place {
    /// Where the path arrives.
    arrive: Spot,
    /// Where it leaves, at a joint of two ends.
    leave: Option<Spot>,
    /// An end at a joint.
    joint: bool,
    /// The joint that closes the path, told as the start of its first curve.
    closing: bool,
    /// An interior knot of the curve.
    knot: bool,
    /// How the path goes through a joint or knot, where the laws beside it were asked, and whether
    /// it turns so slightly that noise may have made it.
    way: Option<(Through, bool)>,
    /// What comparing the laws beside a joint or knot said.
    one: leg::Compared,
    /// The rounding of its points.
    off: Off,
}

impl Place {
    const fn of(spot: Spot) -> Self {
        Self {
            arrive: spot,
            leave: None,
            joint: false,
            closing: false,
            knot: matches!(spot.kind, Kind::Probe),
            way: None,
            one: leg::Compared::Unasked,
            off: spot.off,
        }
    }

    /// The joint of `a`, a curve's end, and `b`, the next one's start.
    fn joint(a: Spot, b: Spot, closing: bool) -> ([Self; 2], usize) {
        let end = |spot| Self {
            joint: true,
            closing,
            ..Self::of(spot)
        };
        let both = Self {
            leave: Some(b),
            off: a.off.max(b.off),
            ..end(a)
        };
        if a.near == b.near {
            ([both, both], 1)
        } else {
            ([end(a), end(b)], 2)
        }
    }

    /// The end the place is told as.
    fn told(&self) -> &Spot {
        match &self.leave {
            Some(b) if self.closing => b,
            _ => &self.arrive,
        }
    }

    /// Where the path goes on.
    fn after(&self) -> &Spot {
        self.leave.as_ref().unwrap_or(&self.arrive)
    }

    const fn near(&self) -> bool {
        self.arrive.near
    }

    /// The place's height: on the plane where a joint's two ends stand on its two sides, else
    /// the nearer of them.
    fn at(&self) -> f64 {
        let (a, b) = (self.arrive.height, self.after().height);
        if a * b < 0.0 {
            0.0
        } else if a.abs() <= b.abs() {
            a
        } else {
            b
        }
    }

    /// The place as the end of a path that stops there.
    const fn lone(mut spot: Spot) -> Self {
        spot.kind = Kind::End;
        Self::of(spot)
    }
}

/// A stretch of near places with the far places beside it.
struct Run<'a> {
    all: &'a [Place],
    /// Whether the first and the last of `all` are far.
    far: [bool; 2],
}

impl Run<'_> {
    /// The near places, by index in `all`.
    fn near(&self) -> core::ops::Range<usize> {
        usize::from(self.far[0])..self.all.len() - usize::from(self.far[1])
    }
}

/// The runs of near places of a part of the path.
fn runs(part: &[Place]) -> Vec<Run<'_>> {
    let mut out = Vec::new();
    let mut from: Option<usize> = None;
    for i in 0..=part.len() {
        let near = part.get(i).is_some_and(Place::near);
        match (from, near) {
            (None, true) => from = Some(i),
            (Some(a), false) => {
                let far = [a > 0, i < part.len()];
                let span = a - usize::from(far[0])..i + usize::from(far[1]);
                if let Some(all) = part.get(span) {
                    out.push(Run { all, far });
                }
                from = None;
            }
            _ => {}
        }
    }
    out
}

/// Which curves' ends the runs read so far hold: per curve, the last run to hold its start and
/// its end.
struct Held {
    ends: Vec<[usize; 2]>,
    run: usize,
}

impl Held {
    fn new(n: usize) -> Self {
        Self {
            ends: vec![[0; 2]; n],
            run: 0,
        }
    }

    /// Takes a new run's places.
    fn take(&mut self, near: &[Place], read: &[ReadPiece<'_>]) {
        self.run += 1;
        for spot in near.iter().flat_map(|p| [&p.arrive, p.after()]) {
            if let (Some(held), Some(r)) = (self.ends.get_mut(spot.piece), read.get(spot.piece)) {
                for (h, t) in held.iter_mut().zip([r.extent.min(), r.extent.max()]) {
                    if spot.t == t {
                        *h = self.run;
                    }
                }
            }
        }
    }

    fn reaches(&self, piece: usize) -> [bool; 2] {
        self.ends
            .get(piece)
            .map_or([false; 2], |held| held.map(|h| h == self.run))
    }
}

/// A stretch of the path on the plane to rounding, or the two places it changes sides between.
#[derive(Clone, Copy)]
struct Zero {
    /// Its places, first and last.
    from: usize,
    to: usize,
    /// The sides the path comes from and goes to; 0 at an end of the path.
    sides: [f64; 2],
}

impl Zero {
    const fn open(&self) -> bool {
        self.sides[0] == 0.0 || self.sides[1] == 0.0
    }
}

/// The path against the plane.
struct Reading<'a> {
    read: &'a [ReadPiece<'a>],
    /// Whether each curve is joined to the next, the last to the first.
    joined: &'a [bool],
    target: &'a Target,
    tol: f64,
}

impl Reading<'_> {
    fn curve(&self, spot: &Spot) -> Option<&ReadPiece<'_>> {
        self.read.get(spot.piece)
    }

    fn position(&self, spot: &Spot) -> Option<Point3> {
        Some(self.curve(spot)?.curve.point(spot.t))
    }

    /// The path's places, parted at its gaps. A closed path starts at a far place, which stands at
    /// its end too; one that never leaves the zone starts at its first curve.
    fn parts(&self) -> Vec<Vec<Place>> {
        let mut parts: Vec<Vec<Place>> = vec![Vec::new()];
        let mut before: Option<Spot> = None;
        for (piece, r) in self.read.iter().enumerate() {
            let joined = piece > 0 && self.joined.get(piece - 1) == Some(&true);
            if piece > 0 && !joined {
                parts.push(Vec::new());
            }
            let Some(part) = parts.last_mut() else { break };
            for (i, e) in r.events.iter().enumerate() {
                let (_, _, height) = self.target.axes.local(r.curve.point(e.t));
                let spot = Spot {
                    piece,
                    t: e.t,
                    kind: e.kind,
                    height,
                    off: r.off(self.target, e.t),
                    near: e.near,
                };
                if i == 0
                    && joined
                    && let Some(a) = before
                {
                    part.pop();
                    let (places, n) = Place::joint(a, spot, false);
                    part.extend(places.into_iter().take(n));
                } else {
                    match part.last_mut() {
                        // A knot's own turn or root is one place with it.
                        Some(last)
                            if !last.joint
                                && last.arrive.t == e.t
                                && last.arrive.kind != Kind::End
                                && e.kind == Kind::Probe =>
                        {
                            last.knot = true;
                        }
                        _ => part.push(Place::of(spot)),
                    }
                }
                before = Some(spot);
            }
        }
        if self.joined.last() == Some(&true) {
            close(&mut parts);
        }
        parts
    }

    /// The meetings of one run, read as the module's introduction says.
    fn meets_of(
        &self,
        run: &Run<'_>,
        held: &mut Held,
        meets: &mut Vec<PathPlaneMeet>,
        work: &mut Work<'_>,
    ) -> Result<(), PathPlaneError> {
        let ways = self.ways(run);
        if let Some((a, b)) = self.lying(run, &ways, work)?
            && let Some(lying) = run.all.get(a..=b)
        {
            let stretches = segments(lying);
            let whose = stretches.first().map_or(0, |s| s.piece);
            let small = size::within(self, &stretches, work).map_err(|source| PathPlaneError {
                piece: whose,
                source,
            })?;
            if !small {
                overlaps(&stretches, meets);
                // What stands before them and after them, each a path that ends there. A lone end
                // of a joint is the lying curve's own: the one before it is off the plane.
                let whole = |p: &Place| !(p.joint && p.leave.is_none());
                if run.far[0]
                    && let Some((p, head)) = run.all.get(..=a).and_then(<[_]>::split_last)
                    && whole(p)
                {
                    let mut all = head.to_vec();
                    all.push(Place::lone(p.arrive));
                    let ways = ways.get(..=a).unwrap_or(&[]);
                    let far = [true, false];
                    self.meets_through(&Run { all: &all, far }, ways, held, meets)?;
                }
                if run.far[1]
                    && let Some((p, tail)) = run.all.get(b..).and_then(<[_]>::split_first)
                    && whole(p)
                {
                    let mut all = vec![Place::lone(*p.after())];
                    all.extend_from_slice(tail);
                    let ways = ways.get(b..).unwrap_or(&[]);
                    let far = [false, true];
                    self.meets_through(&Run { all: &all, far }, ways, held, meets)?;
                }
                return Ok(());
            }
        }
        self.meets_through(run, &ways, held, meets)
    }

    /// The meetings of a run that is stepped through: no part of it lies in the plane.
    fn meets_through(
        &self,
        run: &Run<'_>,
        ways: &[Through],
        held: &mut Held,
        meets: &mut Vec<PathPlaneMeet>,
    ) -> Result<(), PathPlaneError> {
        let near = run.near();
        let places = run.all.get(near.clone()).unwrap_or(&[]);
        held.take(places, self.read);
        let mut zeros = zeros(run);
        for zero in &zeros {
            self.one_meeting(run, ways, zero)?;
        }
        // A small closed path that starts on the plane meets it there once.
        let ends = places.first().zip(places.last()).filter(|_| {
            run.far == [false, false]
                && zeros.len() > 1
                && zeros.first().is_some_and(|z| z.from == near.start)
                && zeros.last().is_some_and(|z| z.to + 1 == near.end)
        });
        if let Some((a, b)) = ends
            && let (Some(from), Some(to)) = (self.position(&a.arrive), self.position(&b.arrive))
            && from.distance(to) <= a.off.point.max(b.off.point)
        {
            zeros.pop();
        }
        let corner = |i: usize| ways.get(i).is_some_and(|w| matches!(w, Through::Corner));
        let before = meets.len();

        let mut group: Vec<Zero> = Vec::new();
        for (k, zero) in zeros.iter().enumerate() {
            group.push(*zero);
            if let Some(next) = zeros.get(k + 1)
                && !(zero.from..=next.to).any(corner)
            {
                self.smooth_between(run, ways, zero, next)?;
                continue;
            }
            meets.extend(self.meet_of(run, &group, held));
            group.clear();
        }

        // The smooth turns just short of the plane, between two corners with no zero.
        let mut from = 0;
        for to in 1..run.all.len() {
            let last = to + 1 == run.all.len();
            if !last && !corner(to) {
                continue;
            }
            // The zeros are in order: the first that ends past `from` is the one to ask.
            let next = zeros.get(zeros.partition_point(|z| z.to < from));
            let off = |i: usize| run.all.get(i).map_or(f64::INFINITY, |p| p.at().abs());
            let rounding = |i: usize| run.all.get(i).map_or(0.0, |p| p.off.height);
            let nearest = (from + 1..to)
                .filter(|&i| is_turn(run, i))
                .min_by(|&a, &b| off(a).total_cmp(&off(b)));
            if let Some(i) = nearest
                && next.is_none_or(|z| to < z.from)
                && [from, to]
                    .into_iter()
                    .all(|b| off(i) + rounding(i).max(rounding(b)) < off(b))
            {
                let i = self.joint_at(run, i);
                meets.extend(self.point(run, i, Contact::Tangent, held));
            }
            from = to;
        }
        if meets.len() > before {
            return Ok(());
        }

        // Nothing but places within the tolerance: the nearest stands for them all.
        let off = |i: usize| run.all.get(i).map_or(f64::INFINITY, |p| p.at().abs());
        let asked: Vec<usize> = near
            .filter(|&i| run.all.get(i).is_some_and(|p| p.arrive.kind != Kind::Probe))
            .collect();
        let least = asked.iter().map(|&i| off(i)).fold(f64::INFINITY, f64::min);
        // Of several as near to rounding the path's own end, which no cut makes, then the first.
        let level = |i: &&usize| {
            let rounding = run.all.get(**i).map_or(0.0, |p| p.off.height);
            off(**i) <= least + 2.0 * rounding
        };
        let is_end = |i: &&usize| {
            run.all
                .get(**i)
                .is_some_and(|p| !p.joint && p.arrive.kind == Kind::End)
        };
        let nearest = asked
            .iter()
            .filter(level)
            .find(is_end)
            .or_else(|| asked.iter().find(level))
            .copied();
        let sides = match (run.far, run.all.first(), run.all.last()) {
            ([true, true], Some(a), Some(b)) => a.at() * b.at(),
            _ => 0.0,
        };
        let contact = if sides > 0.0 {
            Contact::Tangent
        } else {
            Contact::Crossing
        };
        meets.extend(nearest.and_then(|i| self.point(run, i, contact, held)));
        Ok(())
    }

    /// The one meeting of zeros in a row that the path joins smoothly.
    fn meet_of(&self, run: &Run<'_>, group: &[Zero], held: &Held) -> Option<PathPlaneMeet> {
        let (first, last) = (group.first()?, group.last()?);
        let sides = first.sides[0] * last.sides[1];
        let contact = if sides > 0.0 {
            Contact::Tangent
        } else {
            Contact::Crossing
        };
        let at = |z: &Zero, contact| self.place_of(run, z, contact);
        if group.len() == 1 {
            return self.point(run, at(first, contact)?, contact, held);
        }
        // The path's own end on the plane stands before a turn beside it.
        if let Some(end) = [first, last].into_iter().find(|z| z.open()) {
            return self.point(run, at(end, Contact::Tangent)?, Contact::Tangent, held);
        }
        if contact == Contact::Crossing {
            let middle = group.get(group.len() / 2)?;
            return self.point(run, at(middle, contact)?, contact, held);
        }
        let off = |i: usize| run.all.get(i).map_or(0.0, |p| p.at().abs());
        let turn = group
            .iter()
            .zip(group.iter().skip(1))
            .filter_map(|(a, b)| (a.to..=b.from).max_by(|&i, &j| off(i).total_cmp(&off(j))))
            .min_by(|&i, &j| off(i).total_cmp(&off(j)))?;
        self.point(run, self.joint_at(run, turn), contact, held)
    }

    /// The place a zero is told as: its root, or its turn where the path does not pass through,
    /// or the joint that is as near; between two sides with no place on the plane, the nearer.
    fn place_of(&self, run: &Run<'_>, zero: &Zero, contact: Contact) -> Option<usize> {
        let within = || zero.from..=zero.to;
        let place = |i: usize| run.all.get(i);
        let on = |i: usize| place(i).is_some_and(|p| p.at().abs() <= p.off.height);
        // The path's own end on the plane: a joint or root as high beside it is its rounding.
        let end = [(zero.sides[0], zero.from), (zero.sides[1], zero.to)]
            .into_iter()
            .find(|&(side, i)| {
                side == 0.0
                    && on(i)
                    && place(i).is_some_and(|p| !p.joint && p.arrive.kind == Kind::End)
            });
        if let Some((_, i)) = end {
            return Some(i);
        }
        let find = |kind: Kind| {
            within().find(|&i| {
                place(i).is_some_and(|p| p.arrive.kind == kind) && (kind == Kind::Root || on(i))
            })
        };
        let (one, other) = match contact {
            Contact::Crossing => (Kind::Root, Kind::Turn),
            Contact::Tangent => (Kind::Turn, Kind::Root),
        };
        let joint = || within().find(|&i| on(i) && place(i).is_some_and(|p| p.joint));
        let at = find(one)
            .or_else(joint)
            .or_else(|| find(other))
            .or_else(|| {
                let off = |i: usize| place(i).map_or(f64::INFINITY, |p| p.at().abs());
                within().min_by(|&a, &b| off(a).total_cmp(&off(b)))
            })?;
        Some(
            within()
                .find(|&i| on(i) && self.same_place(run, i, at))
                .unwrap_or(at),
        )
    }

    /// The joint beside the place `i` and as high above the plane, if there is one, else `i`.
    fn joint_at(&self, run: &Run<'_>, i: usize) -> usize {
        let height = |i: usize| run.all.get(i).map_or(f64::NAN, Place::at);
        let near = run.near();
        let off = |i: usize| run.all.get(i).map_or(0.0, |p| p.off.height);
        let level = |j: &usize| (height(*j) - height(i)).abs() <= off(*j).max(off(i));
        let mut after = (i..near.end).take_while(level);
        let mut before = (near.start..=i).rev().take_while(level);
        after
            .find(|&j| self.same_place(run, j, i))
            .or_else(|| before.find(|&j| self.same_place(run, j, i)))
            .unwrap_or(i)
    }

    /// Whether the place `joint` is a joint and the place `i` stands there, within the zone. Such
    /// a root or turn is told as the joint.
    fn same_place(&self, run: &Run<'_>, joint: usize, i: usize) -> bool {
        let place = |i: usize| run.all.get(i);
        let at = |i: usize| self.position(place(i)?.told());
        place(joint).is_some_and(|p| p.joint)
            && at(joint)
                .zip(at(i))
                .is_some_and(|(a, b)| a.distance(b) <= self.tol)
    }

    /// The meeting at the place `i` of the run last taken by `held`.
    fn point(
        &self,
        run: &Run<'_>,
        i: usize,
        contact: Contact,
        held: &Held,
    ) -> Option<PathPlaneMeet> {
        let p = run.all.get(i)?;
        let told = p.told();
        let by = match told.kind {
            _ if p.joint => MeetBy::Joint,
            Kind::Root => MeetBy::Root,
            Kind::Turn | Kind::Probe => MeetBy::Turn,
            Kind::End => MeetBy::End,
        };
        Some(PathPlaneMeet::Point(PathPoint {
            piece: told.piece,
            t: told.t,
            point: self.position(told)?,
            contact,
            by,
            reaches: held.reaches(told.piece),
        }))
    }
}

fn undecided(p: &Place) -> PathPlaneError {
    let told = p.told();
    PathPlaneError {
        piece: told.piece,
        source: SurfaceError::Undecided { t: told.t },
    }
}

/// Whether the height turns back at the near place `i`, between the far places or ends.
fn is_turn(run: &Run<'_>, i: usize) -> bool {
    let Some(p) = run.all.get(i) else {
        return false;
    };
    if p.arrive.kind == Kind::Turn {
        return true;
    }
    let height = |i: Option<usize>| i.and_then(|i| run.all.get(i));
    p.joint
        && height(i.checked_sub(1))
            .zip(height(i.checked_add(1)))
            .is_some_and(|(a, b)| {
                (p.arrive.height - a.after().height) * (b.arrive.height - p.after().height) <= 0.0
            })
}

/// The curves' stretches between the places, in the path's order.
fn segments(places: &[Place]) -> Vec<Segment> {
    places
        .iter()
        .zip(places.iter().skip(1))
        .map(|(a, b)| Segment {
            piece: b.arrive.piece,
            from: a.after().t,
            to: b.arrive.t,
        })
        .collect()
}

/// The stretches as overlaps, one for each curve's part.
fn overlaps(segments: &[Segment], meets: &mut Vec<PathPlaneMeet>) {
    let follows = |a: &Segment, b: &Segment| a.piece == b.piece && a.to == b.from;
    for part in segments.chunk_by(follows) {
        if let (Some(a), Some(b)) = (part.first(), part.last())
            && a.from < b.to
            && let Some(t) = Extent1d::new(a.from, b.to)
        {
            let piece = a.piece;
            meets.push(PathPlaneMeet::Overlap { piece, t });
        }
    }
}

/// The run's zeros, in order.
fn zeros(run: &Run<'_>) -> Vec<Zero> {
    let sign = |p: &Place| {
        let h = p.at();
        if h.abs() <= p.off.height {
            0.0
        } else {
            h.signum()
        }
    };
    let mut out: Vec<Zero> = Vec::new();
    // The side the path was last on, and the place it had come to.
    let (mut side, mut on) = (0.0, false);
    for (i, p) in run.all.iter().enumerate() {
        let s = sign(p);
        if s == 0.0 {
            match out.last_mut() {
                Some(z) if on => z.to = i,
                _ => out.push(Zero {
                    from: i,
                    to: i,
                    sides: [side, 0.0],
                }),
            }
            on = true;
            continue;
        }
        if on {
            if let Some(z) = out.last_mut() {
                z.sides[1] = s;
            }
        } else if side * s < 0.0 {
            out.push(Zero {
                from: i - 1,
                to: i,
                sides: [side, s],
            });
        }
        (side, on) = (s, false);
    }
    out
}

/// Joins a closed path's last place to its first and turns it to start at a far place.
fn close(parts: &mut Vec<Vec<Place>>) {
    let ends = parts
        .last()
        .and_then(|p| p.last())
        .zip(parts.first().and_then(|p| p.first()));
    let Some((last, first)) = ends else { return };
    let (seam, n) = Place::joint(last.arrive, *first.after(), true);
    let seam = seam.into_iter().take(n);
    if parts.len() > 1 {
        // A gap parts the path: its tail runs on into its head.
        if let Some(mut tail) = parts.pop() {
            tail.pop();
            tail.extend(seam);
            if let Some(head) = parts.first_mut() {
                tail.extend(head.drain(..).skip(1));
                *head = tail;
            }
        }
        return;
    }
    let Some(whole) = parts.first_mut() else {
        return;
    };
    if whole.iter().all(Place::near) {
        // The path never leaves the plane's zone: it is one place, or lies in it.
        return;
    }
    whole.pop();
    whole.splice(..1, seam);
    if let Some(i) = whole.iter().position(|p| !p.near()) {
        whole.rotate_left(i);
        whole.extend(whole.first().copied());
    }
}
