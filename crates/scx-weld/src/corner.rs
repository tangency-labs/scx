// Written for solidcorex. Apache-2.0.
//! Beads that meet at a corner (row `PF530`, the pin's `corner_beads`): what each corner
//! needs, the blocks an inside corner below 90° cuts from its beads, and the piece an
//! outside corner's wrap-around turns.
//!
//! Each corner is read from its beads' ends ([`EndReading`]: the joint's point, the toes,
//! the supports' normals there and the end's section), pair by pair:
//! - two joints running on (leaving the corner along one line, opposite ways) share one
//!   square end: nothing is added;
//! - an inside corner (each bead's floor toe heading along the other's joint) at 90° or
//!   more: the beads are joined as they are;
//! - an inside corner below 90°: each bead runs into the other's wall and is cut there by a
//!   block ([`WallCut`]: behind the wall's plane, or the wall's own cylinder where it is a
//!   rod or a tube's outside); its toes inside the block count as on their face;
//! - an outside corner of two beads: the first bead's end section turned about the floor's
//!   normal to the second's end (a wrap-around, [`wrap`]); mitred when asked
//!   ([`OutsideCorner::Mitre`]), and always with more beads at the corner (an L of sheets
//!   welded on both sides): each bead carried past the vertex and cut on the plane halfway
//!   between the two;
//! - two beads that share no face cross at the vertex (lapped bars): each runs through
//!   whole and they are joined as they are;
//! - two beads on the two sides of one wall (back to back, or one against the back of the
//!   other's wall, a sheet welded on both sides): the wall parts them, joined as they are.
//!
//! Everything else is refused with its cause ([`CornerWhy`]).

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::{MakeError, Span, Turn, blended_revolve, block, cylinder, prism, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};
use scx_surface::Surface;

use crate::foot::{EndReading, FIT};

/// How far off a cut block's face a toe still lies in it, for a bead of `legs` mm: the
/// pin's `1e-9 (1 + max leg)` (a toe at the wall's own foot lies on the wall's plane to
/// rounding only).
pub(crate) fn slack(legs: [f64; 2]) -> f64 {
    1e-9 * (1.0 + legs[0].max(legs[1]))
}

/// A cut at an inside corner below 90°: the block behind a neighbour's wall that is taken
/// from a bead, the square of side `4 reach` in the wall's plane through `o` (unit normal
/// `n` into the wall), centred on `o` along `x` and `y`, swept `reach` along `n`; kept
/// `ahead` of `o` along `x` it is half that square, from `o` out only. A toe inside the
/// block counts as on its face ([`WallCut::holds`]): just what the cut removes. Behind a
/// wall that is the outside of a cylinder (a tube or a rod, the pin's T29) the cut is that
/// cylinder itself, `rod`, over `reach` either way along its axis from `o`: the wall's own
/// surface, exact.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct WallCut {
    o: Point3,
    n: Vec3,
    x: Vec3,
    y: Vec3,
    reach: f64,
    rod: Option<Rod>,
    ahead: bool,
}

/// A cylinder: a point of its axis, its unit axis and its radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rod {
    origin: Point3,
    axis: Vec3,
    radius: f64,
}

impl Rod {
    /// The cylinder `surface` is, unbounded along its axis; `None` for any other surface.
    pub(crate) fn of(surface: &Surface) -> Option<Self> {
        let Surface::Cylinder(c) = surface else {
            return None;
        };
        Some(Self {
            origin: c.frame().origin(),
            axis: c.frame().z().as_vec(),
            radius: c.radius().mm(),
        })
    }

    /// `p` less its part along the axis from the axis's point: its offset from the axis.
    fn off_axis(&self, p: Point3) -> Vec3 {
        let d = p - self.origin;
        d - self.axis * d.dot(self.axis)
    }
}

impl WallCut {
    /// The block behind the plane through `o` with unit normal `n`, of size `reach`;
    /// `None` for a normal of no direction.
    fn new(o: Point3, n: Vec3, reach: f64) -> Option<Self> {
        let [x, y] = square_to(n)?;
        Some(Self {
            o,
            n,
            x,
            y,
            reach,
            rod: None,
            ahead: false,
        })
    }

    /// The block kept ahead of `o` along `along` (a unit vector in the wall's plane): from
    /// `o` out along it, not back. `None` for `along` off the plane (the pin's `1e-9`).
    fn ahead(self, along: Vec3) -> Option<Self> {
        (along.dot(self.n).abs() <= 1e-9).then(|| Self {
            x: along,
            y: self.n.cross(along),
            ahead: true,
            ..self
        })
    }

    /// The cylinder `rod` over `reach` either way along its axis from `o`; `None` for an
    /// axis of no direction.
    fn inside(o: Point3, rod: Rod, reach: f64) -> Option<Self> {
        let [x, y] = square_to(rod.axis)?;
        Some(Self {
            o,
            n: rod.axis,
            x,
            y,
            reach,
            rod: Some(rod),
            ahead: false,
        })
    }

    /// Whether `p` lies in the block, to `slack`; in the cylinder, a toe also within
    /// `2 reach` of the corner (no more than the plane's block excuses).
    pub(crate) fn holds(&self, p: Point3, slack: f64) -> bool {
        let d = p - self.o;
        if let Some(rod) = self.rod {
            return rod.off_axis(p).length() <= rod.radius + slack
                && d.dot(rod.axis).abs() <= self.reach + slack
                && d.length() <= 2.0 * self.reach + slack;
        }
        let (depth, side) = (d.dot(self.n), 2.0 * self.reach + slack);
        depth > -slack
            && depth <= self.reach + slack
            && d.dot(self.x).abs() <= side
            && (!self.ahead || d.dot(self.x) >= -slack)
            && d.dot(self.y).abs() <= side
    }

    /// Whether the arc `c + rx cos t x + ry sin t y` (`frame`'s origin and axes), `t` in
    /// `[lo, hi]`, lies wholly in the block to `slack` ([`WallCut::holds`] at every point):
    /// read in closed form for a rod's cut and a circle (the rod's foot on a floor): its
    /// centre's distance off the axis plus its radius within the rod's, its reach along the
    /// axis within the cut's, and its farthest point from the corner within `2 reach`.
    /// `false` otherwise, and for a box's cut, which takes lines only
    /// ([`WallCut::span_of`]).
    pub(crate) fn holds_arc(
        &self,
        frame: &Frame,
        [rx, ry]: [f64; 2],
        [lo, hi]: [f64; 2],
        slack: f64,
    ) -> bool {
        let Some(rod) = self.rod else {
            return false;
        };
        let (c, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
        let r = rx.abs();
        // a circle: every point lies within `r` of its centre, off the axis and along it
        let tilt = r * (x.dot(rod.axis).abs() + y.dot(rod.axis).abs());
        let d = c - self.o;
        if r != ry.abs()
            || rod.off_axis(c).length() + r > rod.radius + slack
            || d.dot(rod.axis).abs() + tilt > self.reach + slack
        {
            return false;
        }
        // `|p(t) - o|² = k + a cos t + b sin t`, its most at an end or where its derivative
        // is zero
        let (k, a, b) = (d.dot(d) + r * r, 2.0 * rx * d.dot(x), 2.0 * ry * d.dot(y));
        let at = |t: f64| {
            let (sin, cos) = fmath::sin_cos(t);
            k + a * cos + b * sin
        };
        let mut most = at(lo).max(at(hi));
        let turn = fmath::atan2(b, a);
        let first = ((lo - turn) / core::f64::consts::TAU).ceil();
        if first.is_finite() {
            let mut t = turn + first * core::f64::consts::TAU;
            while t <= hi {
                most = most.max(at(t));
                t += core::f64::consts::TAU;
            }
        }
        let ball = 2.0 * self.reach + slack;
        most <= ball * ball
    }

    /// The parameters of the line `o + d t` inside the block to `slack` (the region
    /// [`WallCut::holds`] reads, convex, so one span), `None` where it misses: the box's
    /// slabs clipped in turn, or the rod's axial slab, its cylinder and the ball of `2 reach`
    /// about the corner.
    pub(crate) fn span_of(&self, o: Point3, d: Vec3, slack: f64) -> Option<[f64; 2]> {
        let r = o - self.o;
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        let mut clip = |a: f64, b: f64| {
            lo = lo.max(a);
            hi = hi.min(b);
        };
        let side = 2.0 * self.reach + slack;
        let slabs = if let Some(rod) = self.rod {
            // `|q(t)|² <= m²` for `q` affine in `t`: a quadratic's span
            let within = |q0: Vec3, q1: Vec3, m: f64| -> Option<[f64; 2]> {
                let (a, b, c) = (q1.dot(q1), q0.dot(q1), q0.dot(q0) - m * m);
                if a == 0.0 {
                    return (c <= 0.0).then_some([f64::NEG_INFINITY, f64::INFINITY]);
                }
                let disc = b * b - a * c;
                (disc >= 0.0).then(|| {
                    let root = disc.sqrt();
                    [(-b - root) / a, (-b + root) / a]
                })
            };
            let off = rod.off_axis(o);
            let along = d - rod.axis * d.dot(rod.axis);
            let [a, b] = within(off, along, rod.radius + slack)?;
            clip(a, b);
            let [a, b] = within(r, d, side)?;
            clip(a, b);
            [(rod.axis, -self.reach - slack, self.reach + slack)].to_vec()
        } else {
            let back = if self.ahead { -slack } else { -side };
            [
                (self.n, -slack, self.reach + slack),
                (self.x, back, side),
                (self.y, -side, side),
            ]
            .to_vec()
        };
        for (axis, a, b) in slabs {
            let (k, v) = (r.dot(axis), d.dot(axis));
            if v == 0.0 {
                if k < a || k > b {
                    return None;
                }
                continue;
            }
            let (t1, t2) = ((a - k) / v, (b - k) / v);
            clip(t1.min(t2), t1.max(t2));
        }
        (lo <= hi).then_some([lo, hi])
    }

    /// The block as a body (the pin's `wall_block`): the box behind the wall's plane, or
    /// the cylinder from `reach` below the corner along the axis to `reach` above it.
    pub(crate) fn block(&self, cx: &mut Cx<'_>) -> Result<Brep, PieceFault> {
        let h = 2.0 * self.reach;
        if let Some(rod) = self.rod {
            let base = self.o - rod.off_axis(self.o) - rod.axis * self.reach;
            let frame = Frame::new(base, rod.axis, self.x).ok_or(PieceFault::Frame)?;
            let made = cylinder(&frame, Length::from_mm(rod.radius), Length::from_mm(h), cx);
            return Ok(made.map_err(PieceFault::Make)?.body);
        }
        // from the vertex out only, where it is kept ahead
        let (back, wide) = if self.ahead { (0.0, h) } else { (h, 2.0 * h) };
        let origin = self.o - self.x * back - self.y * h;
        let frame = Frame::new(origin, self.n, self.x).ok_or(PieceFault::Frame)?;
        let size = [wide, 2.0 * h, self.reach].map(Length::from_mm);
        Ok(block(&frame, size, cx).map_err(PieceFault::Make)?.body)
    }
}

/// Two unit vectors square to `dir` and to each other, `u × v` along `dir`.
fn square_to(dir: Vec3) -> Option<[Vec3; 2]> {
    let pick = if dir.x.abs() <= dir.y.abs() && dir.x.abs() <= dir.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if dir.y.abs() <= dir.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = pick.cross(dir).normalized()?.as_vec();
    let v = dir.normalized()?.as_vec().cross(u);
    Some([u, v])
}

/// How two beads round an outside corner meet (the pin's `OutsideCorner`): wrapped round it
/// by default, or mitred to a sharp point. Three or more beads at an outside corner (an L of
/// sheets welded on both sides) always meet the outside pair in a sharp point, whichever is
/// asked.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum OutsideCorner {
    /// A wrap-around about the floor's normal from the first bead's end section to the
    /// second's.
    #[default]
    Wrap,
    /// Each bead carried past the vertex and cut on the plane halfway between the two: the
    /// beads meet in a sharp edge. Straight joints between two planes only.
    Mitre,
}

/// How each outside corner of a weld is met: as `at` says for it, else as `all` says
/// ([`crate::beads_at`]; the pin's `OutsideCorners`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OutsideCorners {
    /// The corners not in `at`.
    pub all: OutsideCorner,
    /// Single corners: a place within the weld's fit (0.01 mm) of the corner's point, and how
    /// that corner is met.
    pub at: Vec<(Point3, OutsideCorner)>,
}

impl From<OutsideCorner> for OutsideCorners {
    fn from(all: OutsideCorner) -> Self {
        Self {
            all,
            at: Vec::new(),
        }
    }
}

/// An outside corner of a weld as it was built ([`crate::beads_at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerRead {
    /// The corner's point.
    pub at: Point3,
    /// How it was met. Three or more beads are mitred whichever is asked for all corners.
    pub how: OutsideCorner,
    /// Whether the checks before a mitre pass there: its two beads have the same legs, their
    /// walls are square to the floor, their ends turn into each other and their joints are
    /// straight between planes. Read from the beads' ends; no mitre is built to find out.
    ///
    /// One case is missed: a leg past its flat face runs on over a round only on a bead with no
    /// mitre. This is `true` there, and a mitre asked for is refused with the bead's own error.
    pub mitre_builds: bool,
}

/// Why beads meeting at a corner are not built (the pin refuses each as
/// `BeadsMeetAtVertex`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerWhy {
    /// The ends are linked through others within the weld's fit but are not all within it
    /// of each other.
    Spread,
    /// A closed joint has both its ends there, meeting others too.
    BothEnds,
    /// Below 90° inside, a bead cut at the other's wall runs on named spans and its span
    /// there is no longer than its part behind that wall: past the span's end the run stops
    /// (the pin's `corner_beads`, a weld in spans).
    Spans,
    /// A bead's legs are not two distances.
    Legs,
    /// Two joints leave the corner the same way and their beads are not on the two sides of
    /// one wall: they overlap.
    Overlap,
    /// Two beads do not lie on exactly one common face (the floor).
    NoFloor,
    /// One bead turns inside and the other outside.
    Mixed,
    /// Below 90° inside, a wall is neither a plane nor the outside of a cylinder (each bead
    /// is cut at the other's wall: its plane, or the cylinder itself); or
    /// wrapped outside with a wall leaning out over its bead, a wall is not flat within the
    /// weld's fit, a plane or a surface proved within it of one (the part's corner is cut
    /// from the wrap behind both walls' planes).
    WallNotPlane,
    /// Below 90° inside or mitred outside, a wall is not square to the floor at the corner
    /// to the weld's fit (the cut's block and the mitre are sized for a square wall).
    WallNotSquare,
    /// Below 90° inside, a bead, with the beads it runs on into smoothly, is no longer than
    /// its part behind the other's wall.
    TooShort,
    /// Mitred outside, a joint is not straight between two planes (each bead is carried
    /// past the vertex along its own line).
    NotStraight,
    /// Outside, the floor is not a plane (its normal is the turning axis).
    FloorNotPlane,
    /// Mitred outside, the two beads' legs differ on the floor or on the walls.
    LegsDiffer,
    /// Mitred outside, the first bead's end turned onto the second's misses it by more than
    /// the weld's fit.
    TurnedGap,
    /// Wrapped outside, a wall leans back from its bead past the weld's fit: the wrap's
    /// section would reach behind its turning axis (the pin refuses the corner too).
    LeansAway,
    /// A wrap is asked for this one corner ([`OutsideCorners::at`]) where three or more beads
    /// meet: their outside pair is always mitred.
    WrapOfMany,
}

impl CornerWhy {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Spread => "spread",
            Self::BothEnds => "both_ends",
            Self::Spans => "spans",
            Self::Legs => "legs",
            Self::Overlap => "overlap",
            Self::NoFloor => "no_floor",
            Self::Mixed => "mixed",
            Self::WallNotPlane => "wall_not_plane",
            Self::WallNotSquare => "wall_not_square",
            Self::TooShort => "too_short",
            Self::NotStraight => "not_straight",
            Self::FloorNotPlane => "floor_not_plane",
            Self::LegsDiffer => "legs_differ",
            Self::TurnedGap => "turned_gap",
            Self::LeansAway => "leans_away",
            Self::WrapOfMany => "wrap_of_many",
        }
    }
}

/// A bead's end at a corner: its joint's index, whether it is the joint's start, its parts
/// (one per support), its legs, whether the joint runs straight between two planes, and its
/// reading.
pub(crate) struct CornerEnd {
    pub joint: usize,
    pub at_start: bool,
    pub parts: [usize; 2],
    pub legs: [f64; 2],
    pub straight: bool,
    pub end: EndReading,
}

impl CornerEnd {
    /// Whether side `i`'s face is a plane (false past the two sides).
    fn planar(&self, i: usize) -> bool {
        self.end.planar.get(i).copied().unwrap_or(false)
    }

    /// Whether side `i`'s face is flat within the weld's fit: a plane, or a NURBS surface
    /// proved within it of one (the pin's `CornerEnd::flat`; false past the two sides).
    fn flat(&self, i: usize) -> bool {
        self.end.flat.get(i).copied().unwrap_or(false)
    }

    /// Side `i`'s leg.
    fn leg(&self, i: usize) -> Option<f64> {
        self.legs.get(i).copied()
    }

    /// Its supports' faces, each with its part.
    fn faces(&self) -> [(usize, scx_brep::FaceId); 2] {
        [
            (self.parts[0], self.end.faces[0]),
            (self.parts[1], self.end.faces[1]),
        ]
    }

    /// The unit direction from the root to the toe on support `i`.
    fn toward(&self, i: usize) -> Option<Vec3> {
        let foot = self.end.feet.get(i)?;
        Some((*foot - self.end.root).normalized()?.as_vec())
    }

    /// How far the toe on support `w` stands off the normal of support `j` (the floor)
    /// through the root: `leg sin δ` for a wall `δ` off square to the floor, read from the
    /// toe's place.
    fn off_square(&self, j: usize, w: usize) -> Option<f64> {
        let axis = *self.end.root_normals.get(j)?;
        let rise = *self.end.feet.get(w)? - self.end.root;
        Some((rise - axis * rise.dot(axis)).length())
    }

    /// How the wall (support `w`) stands over the floor (support `j`) at the end (the pin's
    /// `wrap_end`): how far its toe stands out over the bead from the floor's normal through
    /// the root (negative: back from it), the wall's lean off square to the floor in degrees
    /// (signed alike), and the wall's unit normal toward the bead.
    fn stand(&self, j: usize, w: usize) -> Option<(f64, f64, Vec3)> {
        let u = self.toward(j)?;
        let rise = *self.end.feet.get(w)? - self.end.root;
        let off = rise.dot(u);
        let lean = fmath::atan2(off, (rise - u * off).length()).to_degrees();
        let mut normal = self.end.away.cross(self.toward(w)?).normalized()?.as_vec();
        if normal.dot(u) < 0.0 {
            normal = -normal;
        }
        Some((off, lean, normal))
    }

    /// The end's profile from the floor's toe (support `floor`) to the wall's.
    fn profile(&self, floor: usize) -> Profile {
        let mut points: Vec<Point3> = Vec::with_capacity(self.end.rows.len());
        let mut weights = Vec::with_capacity(self.end.rows.len());
        for r in &self.end.rows {
            let w = r[3];
            points.push(Point3::new(r[0] / w, r[1] / w, r[2] / w));
            weights.push(w);
        }
        if floor != 0 {
            points.reverse();
            weights.reverse();
        }
        Profile {
            root: self.end.root,
            points,
            weights,
        }
    }
}

/// The outside corner's piece: end `end` of the corner's ends turned by `angle` about the
/// line through its root along `axis` while its section blends into end `other`'s (their
/// floor supports `floors`). Where a wall leans out over its bead, `corner` holds both
/// walls' unit normals toward their beads and the block's reach: the part's corner is cut
/// from the piece behind both walls' planes; `lean` is then the larger lean in degrees,
/// what the user is told ([`Leaning`](crate::Leaning)). `plain` where the first end's
/// profile turned meets the second's within the weld's fit: the blend is then the plain
/// revolve of the first, made with its exact surfaces.
pub(crate) struct Wrap {
    pub end: usize,
    pub other: usize,
    pub floors: [usize; 2],
    pub axis: Vec3,
    pub angle: f64,
    pub corner: Option<([Vec3; 2], f64)>,
    pub lean: Option<f64>,
    pub plain: bool,
}

/// What a corner adds: the cuts on each end's bead (by end index) with the bound on the
/// bead's part behind the wall (`lead / sine`; none for a mitre's cut), the wraps, how far
/// each mitred end's bead is carried past the vertex (by end index), and the pairs of ends
/// that run on smoothly into each other (by end index); `outside` how its outside pair is
/// met, none where it has none. A bead no longer than its part behind a wall has the cut
/// placed on the beads it runs on into as well (the pin's T29: a tube's foot split by its
/// seam near the corner), across corners ([`crate::beads`]).
pub(crate) struct CornerPlan {
    pub cuts: Vec<(usize, WallCut, Option<f64>)>,
    pub wraps: Vec<Wrap>,
    pub carry: Vec<(usize, f64)>,
    pub smooth: Vec<[usize; 2]>,
    pub outside: Option<OutsideRead>,
}

/// How a corner's outside pair of beads is met, and whether a mitre builds there
/// ([`mitre_holds`]).
#[derive(Clone, Copy)]
pub(crate) struct OutsideRead {
    pub how: OutsideCorner,
    pub mitre_builds: bool,
}

/// The corner at `at` of `ends` with the signed sagitta `sagitta`, an outside pair met as
/// `outside` asks, read pair by pair (the module docs; the pin's `corner_beads`); and how its
/// outside pair is met, known also where the corner is then refused.
pub(crate) fn plan(
    at: Point3,
    ends: &[CornerEnd],
    sagitta: f64,
    outside: OutsideCorner,
) -> (Option<OutsideRead>, Result<CornerPlan, CornerWhy>) {
    let mut out = CornerPlan {
        cuts: Vec::new(),
        wraps: Vec::new(),
        carry: Vec::new(),
        smooth: Vec::new(),
        outside: None,
    };
    for a in 0..ends.len() {
        for b in (a + 1)..ends.len() {
            let (Some(ea), Some(eb)) = (ends.get(a), ends.get(b)) else {
                continue;
            };
            let two = [(a, ea), (b, eb)];
            if let Err(why) = pair(at, ends.len(), two, sagitta, outside, &mut out) {
                return (out.outside, Err(why));
            }
        }
    }
    (out.outside, Ok(out))
}

/// Whether bead `b` at a corner lies against the back of bead `a`'s wall (support `wa`, a
/// plane; `ja` its floor; the pin's `against_back_of`, T26): one of `b`'s toes runs along
/// `a` away from the vertex, so along `a`'s wall, and `b` leaves the vertex on the wall's
/// far side from `a`'s floor, no toe in front of it. The wall parts the two: a sheet welded
/// on both sides. Read at the vertex, to the angle zero; `None` where a direction is
/// missing.
fn against_back_of(a: &CornerEnd, ja: usize, wa: usize, b: &CornerEnd) -> Option<bool> {
    if !a.planar(wa) {
        return Some(false);
    }
    let (floor, wall) = (a.toward(ja)?, a.toward(wa)?);
    // the wall's normal, toward `a`'s floor (its front)
    let mut n = a.end.away.cross(wall).normalized()?.as_vec();
    if n.dot(floor) < 0.0 {
        n = -n;
    }
    let feet = [b.toward(0)?, b.toward(1)?];
    let away = a.end.away;
    let along = feet
        .iter()
        .any(|f| f.cross(away).length() <= EFF_ZERO_RAD && f.dot(away) > 0.0);
    Some(
        along && b.end.away.dot(n) < -EFF_ZERO_RAD && feet.iter().all(|f| f.dot(n) <= EFF_ZERO_RAD),
    )
}

/// One pair of a corner's ends.
fn pair(
    vertex: Point3,
    count: usize,
    [(a, ea), (b, eb)]: [(usize, &CornerEnd); 2],
    sagitta: f64,
    outside: OutsideCorner,
    out: &mut CornerPlan,
) -> Result<(), CornerWhy> {
    let (away_a, away_b) = (ea.end.away, eb.end.away);
    // two edges running on smoothly share one square end: joined as they are (taken first:
    // collinear pieces share both their faces)
    let sine = away_a.cross(away_b).length();
    if sine <= EFF_ZERO_RAD && away_a.dot(away_b) < 0.0 {
        out.smooth.push([a, b]);
        return Ok(());
    }
    // the face both beads lie on (the floor), and each bead's other face (its wall)
    let fa = ea.faces();
    let common: Vec<_> = eb.faces().into_iter().filter(|f| fa.contains(f)).collect();
    // beads that share no face cross at the vertex (lapped bars: one bead above the joint,
    // one below): each runs through whole and they are joined as they are, the overlap
    // once (the pin's T27)
    if common.is_empty() && sine > EFF_ZERO_RAD {
        return Ok(());
    }
    let [face] = common[..] else {
        return Err(if sine <= EFF_ZERO_RAD {
            CornerWhy::Overlap
        } else {
            CornerWhy::NoFloor
        });
    };
    let side_on = |e: &CornerEnd| e.faces().iter().position(|&f| f == face);
    let (Some(ja), Some(jb)) = (side_on(ea), side_on(eb)) else {
        return Err(CornerWhy::NoFloor);
    };
    let (wa, wb) = (1 - ja, 1 - jb);
    let dirs = (ea.toward(ja), eb.toward(jb), ea.toward(wa), eb.toward(wb));
    let (Some(ua), Some(ub), Some(wa_dir), Some(wb_dir)) = dirs else {
        return Err(CornerWhy::NoFloor);
    };
    let off = |e: &CornerEnd, j: usize, w: usize| e.off_square(j, w).unwrap_or(f64::INFINITY);
    // two beads leaving the vertex the same way: back to back on the two sides of one wall
    // (a sheet welded on both sides), their walls' toes along each other and their floors'
    // toes on either side of them, joined as they are; any other such pair overlaps
    if sine <= EFF_ZERO_RAD {
        let one_wall = wa_dir.cross(wb_dir).length() <= EFF_ZERO_RAD && wa_dir.dot(wb_dir) > 0.0;
        return if one_wall && wa_dir.cross(ua).dot(wa_dir.cross(ub)) < 0.0 {
            Ok(())
        } else {
            Err(CornerWhy::Overlap)
        };
    }
    // a bead against the back of the other's wall (a sheet welded on both sides): the wall
    // parts them, joined as they are (the pin's T26)
    let back = |x: &CornerEnd, j: usize, w: usize, y: &CornerEnd| {
        against_back_of(x, j, w, y).ok_or(CornerWhy::NoFloor)
    };
    if back(ea, ja, wa, eb)? || back(eb, jb, wb, ea)? {
        return Ok(());
    }
    // inside or outside by signs: on the floor `away_b` leaves the corner at `sine` off
    // `away_a`'s line, so `away_b · ua` is that sine to the feet's accuracy
    let inside_ab = away_b.dot(ua) > 0.0;
    let inside_ba = away_a.dot(ub) > 0.0;
    if inside_ab != inside_ba {
        return Err(CornerWhy::Mixed);
    }
    if inside_ab {
        // below 90° each bead runs into the other's wall: cut it there (90° to rounding
        // is the plain join, the same body)
        if away_a.dot(away_b) > EFF_ZERO_RAD {
            // each wall square to the floor, as round an outside corner: the block is sized
            // for a square wall (a bead's part behind a leaning wall runs farther along it
            // than `lead / sine`)
            if off(ea, ja, wa) + off(eb, jb, wb) > FIT {
                return Err(CornerWhy::WallNotSquare);
            }
            // each bead's part behind the other's wall runs at most `lead / sine` along it
            // (a curved wall is the outside of a cylinder, convex toward the bead: it recedes
            // from the other bead, whose part behind it is shorter still)
            for (me, e, wall, ww, w, u) in
                [(a, ea, eb, wb, wb_dir, ub), (b, eb, ea, wa, wa_dir, ua)]
            {
                let lead = e.legs[0].max(e.legs[1]) + sagitta.abs();
                let reach = 4.0 * lead / sine;
                let cut = if wall.planar(ww) {
                    let mut n = wall
                        .end
                        .away
                        .cross(w)
                        .normalized()
                        .ok_or(CornerWhy::WallNotSquare)?
                        .as_vec();
                    if n.dot(u) > 0.0 {
                        n = -n;
                    }
                    let block = WallCut::new(vertex, n, reach).ok_or(CornerWhy::NoFloor)?;
                    // a curved bead (a tube's foot) can come round behind the wall's plane
                    // far from the corner, past the wall: its block is kept ahead of the
                    // vertex along the wall's foot, where the wall is; every point of the
                    // bead near the corner lies there (inside the corner its floor's foot
                    // leaves toward the wall's bead)
                    if e.straight {
                        block
                    } else {
                        block.ahead(wall.end.away).ok_or(CornerWhy::NoFloor)?
                    }
                } else {
                    // the outside of a cylinder whose material is inside it (the wall's own
                    // bead leaves it along the floor away from its axis); any other curved
                    // wall is refused
                    let rod = wall
                        .end
                        .rods
                        .get(ww)
                        .copied()
                        .flatten()
                        .filter(|r| u.dot(r.off_axis(vertex)) > 0.0)
                        .ok_or(CornerWhy::WallNotPlane)?;
                    WallCut::inside(vertex, rod, reach).ok_or(CornerWhy::NoFloor)?
                };
                out.cuts.push((me, cut, Some(lead / sine)));
            }
        }
        return Ok(());
    }
    // an outside corner: a planar floor, whose normal (exact for a plane) is the turning
    // axis, turning `ua` to `ub`
    if !(ea.planar(ja) && eb.planar(jb)) {
        return Err(CornerWhy::FloorNotPlane);
    }
    let Some(&normal) = ea.end.root_normals.get(ja) else {
        return Err(CornerWhy::NoFloor);
    };
    let axis = if ua.cross(ub).dot(normal) >= 0.0 {
        normal
    } else {
        -normal
    };
    let angle = fmath::acos(ua.dot(ub).clamp(-1.0, 1.0));
    let mitre = mitre_holds([(ea, ja), (eb, jb)], axis, angle);
    let wrapped = count == 2 && outside == OutsideCorner::Wrap;
    out.outside = Some(OutsideRead {
        how: if wrapped {
            OutsideCorner::Wrap
        } else {
            OutsideCorner::Mitre
        },
        mitre_builds: mitre.is_ok(),
    });
    // two beads: wrapped round, the section blending from the first's to the second's,
    // whatever their legs and faces and however the walls lean (the pin's Q06), unless a
    // mitre is asked (Q03)
    if wrapped {
        let (Some(sa), Some(sb)) = (ea.stand(ja, wa), eb.stand(jb, wb)) else {
            return Err(CornerWhy::NoFloor);
        };
        // a wall leaning back puts the section behind the axis; one leaning out turns into
        // the part's corner, which is cut from the piece behind both walls' planes, so both
        // must then be flat: planes, or surfaces proved within the fit of one (an upright
        // wall made as a B-spline too)
        if sa.0 < -FIT || sb.0 < -FIT {
            return Err(CornerWhy::LeansAway);
        }
        let over = sa.0 > FIT || sb.0 > FIT;
        if over && !(ea.flat(wa) && eb.flat(wb)) {
            return Err(CornerWhy::WallNotPlane);
        }
        let lead = ea.legs[0].max(ea.legs[1]).max(eb.legs[0]).max(eb.legs[1]) + sagitta.abs();
        let leaning = sa.0.abs() > FIT || sb.0.abs() > FIT;
        // the blend of two sections the turn carries one onto the other within the fit is
        // their revolve: made as one, its walls the exact surfaces of revolution (planes,
        // cones, tori) rather than the blend's NURBS form of them
        let turned = ea.profile(ja).turned(ea.end.root, axis, angle);
        let plain = turned_gap(&turned, &eb.profile(jb)).is_some_and(|g| g <= FIT);
        let lean = if sa.1.abs() >= sb.1.abs() { sa.1 } else { sb.1 };
        out.wraps.push(Wrap {
            end: a,
            other: b,
            floors: [ja, jb],
            axis,
            angle,
            corner: over.then_some(([sa.2, sb.2], 4.0 * lead)),
            lean: leaning.then_some(lean),
            plain,
        });
        return Ok(());
    }
    // mitred on request, or more beads (an L of sheets welded on both sides): the outside
    // pair is mitred
    mitre?;
    {
        // each bead carried past the vertex along its own line and kept to its cell,
        // `(p - v)·a_i >= (p - v)·a_j` (`a` the beads' directions away from the vertex): a
        // block behind the plane between the two cells is cut from each. Straight joints
        // between planes only
        let cos = away_a.dot(away_b);
        for (me, mine, other) in [(a, ea, eb), (b, eb, ea)] {
            // a point of the section `lead` at most from the root, carried `s` past the
            // vertex, is in its cell where `s (1 - cos) <= q·a_j`, and `q·a_j` is at most
            // `lead sqrt(1 - cos²)` (`q` square to `a_i`): carried twice that far, and the
            // block reaches every point carried, `carry + lead` from the vertex
            let lead = mine.legs[0].max(mine.legs[1]) + sagitta.abs();
            let carry = 2.0 * lead * ((1.0 + cos) / (1.0 - cos)).sqrt();
            let n = (other.end.away - mine.end.away)
                .normalized()
                .ok_or(CornerWhy::Overlap)?
                .as_vec();
            let cut = WallCut::new(vertex, n, 2.0 * (carry + lead)).ok_or(CornerWhy::Overlap)?;
            out.cuts.push((me, cut, None));
            out.carry.push((me, carry));
        }
    }
    Ok(())
}

/// Whether a mitre builds between two beads' ends (each with its floor support) that turn into
/// each other by `angle` about `axis`: two beads of the same legs, their walls square to the
/// floor, the first end's profile turned to the second's meeting it within the weld's fit (the
/// gap bounded over the whole profile), and straight joints between planes.
fn mitre_holds(
    [(ea, ja), (eb, jb)]: [(&CornerEnd, usize); 2],
    axis: Vec3,
    angle: f64,
) -> Result<(), CornerWhy> {
    let (wa, wb) = (1 - ja, 1 - jb);
    if ea.leg(ja) != eb.leg(jb) || ea.leg(wa) != eb.leg(wb) {
        return Err(CornerWhy::LegsDiffer);
    }
    let off = |e: &CornerEnd, j: usize, w: usize| e.off_square(j, w).unwrap_or(f64::INFINITY);
    if off(ea, ja, wa) + off(eb, jb, wb) > FIT {
        return Err(CornerWhy::WallNotSquare);
    }
    let turned = ea.profile(ja).turned(ea.end.root, axis, angle);
    if !turned_gap(&turned, &eb.profile(jb)).is_some_and(|g| g <= FIT) {
        return Err(CornerWhy::TurnedGap);
    }
    if !(ea.straight && eb.straight) {
        return Err(CornerWhy::NotStraight);
    }
    Ok(())
}

/// A bead's end profile at a corner: the root, and the section's control points from the
/// floor's toe to the wall's with their weights.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Profile {
    root: Point3,
    points: Vec<Point3>,
    weights: Vec<f64>,
}

impl Profile {
    /// The profile turned by `angle` (radians, positive about the unit `axis`) about the
    /// line through `at` along `axis`.
    fn turned(&self, at: Point3, axis: Vec3, angle: f64) -> Self {
        let (sin, cos) = fmath::sin_cos(angle);
        let turn = |p: Point3| {
            let v = p - at;
            at + v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
        };
        Self {
            root: turn(self.root),
            points: self.points.iter().map(|&p| turn(p)).collect(),
            weights: self.weights.clone(),
        }
    }

    /// Point `i`'s weight: 1 where none is stored or it is not positive.
    fn weight(&self, i: usize) -> f64 {
        self.weights
            .get(i)
            .copied()
            .filter(|w| *w > 0.0)
            .unwrap_or(1.0)
    }
}

/// A bound on the distance between the profiles `a` and `b` over the whole of each (the
/// pin's `turned_gap`): the roots apart, the rungs (lines from the root to the end points,
/// apart by no more than their ends), and the sections. Two rational curves on one basis,
/// `P = Σ l_i C_i`, differ by at most `max |C_i - C'_i| + Σ |l_i - l'_i| max |C'_i - O|`
/// for any point `O`, and `Σ |l_i - l'_i| <= (M - m) / m` where the weights' ratios
/// `w'_i / w_i` lie in `[m, M]`; `O` is `b`'s root. Rounding is added (`1e-12` of the
/// profile's size, the pin's). `None` where they are not on one basis.
fn turned_gap(a: &Profile, b: &Profile) -> Option<f64> {
    if a.points.len() != b.points.len() || a.points.is_empty() {
        return None;
    }
    let (mut low, mut high) = (f64::INFINITY, 0.0_f64);
    let (mut apart, mut reach) = (0.0_f64, 0.0_f64);
    for (i, (&p, &q)) in a.points.iter().zip(&b.points).enumerate() {
        let ratio = b.weight(i) / a.weight(i);
        low = low.min(ratio);
        high = high.max(ratio);
        apart = apart.max(p.distance(q));
        reach = reach.max(q.distance(b.root));
    }
    let section = apart + (high - low) / low * reach;
    let size = b.root.x.abs().max(b.root.y.abs()).max(b.root.z.abs());
    let rounding = 1e-12 * (1.0 + size + reach);
    Some(a.root.distance(b.root).max(section) + rounding)
}

/// Why a corner's block or wrap is not made: its frame has no direction, its profile is
/// not a region, the maker refused it, or the wrap's corner was not cut.
#[derive(Debug)]
pub(crate) enum PieceFault {
    Frame,
    Profile(PlanarError),
    Make(MakeError),
    Boolean(BooleanError),
}

/// End `e`'s profile (floor support `floor`) in the half-plane through the axis along `x`
/// (the line through `root` along the unit `axis`; the pin's `wrap_end`): from the root along
/// the floor to its toe, the end section to the wall's toe, and back to the root, each
/// point read as its distance out along `x` and its height along `axis`. A point off that
/// half-plane past the weld's fit is [`PieceFault::Frame`]; one within the fit behind the
/// axis is on it.
fn wrap_end(
    e: &CornerEnd,
    floor: usize,
    root: Point3,
    axis: Vec3,
    x: Vec3,
    cx: &Cx<'_>,
) -> Result<Region, PieceFault> {
    let defect = || PieceFault::Frame;
    let side = axis.cross(x);
    let flat = |p: Point3| -> Result<Point2, PieceFault> {
        let d = p - root;
        if d.dot(side).abs() > FIT {
            return Err(defect());
        }
        let r = d.dot(x);
        Ok(Point2::new(
            if (-FIT..0.0).contains(&r) { 0.0 } else { r },
            d.dot(axis),
        ))
    };
    let profile = e.profile(floor);
    let (Some(&first), Some(&last)) = (profile.points.first(), profile.points.last()) else {
        return Err(defect());
    };
    let (p0, f, g) = (flat(root)?, flat(first)?, flat(last)?);
    let crown = match profile.points.len() {
        2 => Segment::Line { start: f, end: g },
        5 => {
            let apex = flat(*profile.points.get(2).ok_or_else(defect)?)?;
            let centre = circumcentre(f, apex, g).ok_or_else(defect)?;
            let turn = (apex.x - f.x) * (g.y - f.y) - (apex.y - f.y) * (g.x - f.x);
            Segment::Arc {
                centre,
                start: f,
                end: g,
                // start, apex, end counter-clockwise: a forward arc
                sense: if turn > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            }
        }
        _ => return Err(defect()),
    };
    let outer = vec![
        Segment::Line { start: p0, end: f },
        crown,
        Segment::Line { start: g, end: p0 },
    ];
    Region::new(outer, Vec::new(), cx.doc.resolution()).map_err(PieceFault::Profile)
}

/// The outside corner's piece (the pin's `wrap_piece`): end `ea`'s profile turned about the
/// floor's normal through its root to end `eb`'s, the section blending from the first's
/// into the second's ([`wrap_end`], [`blended_revolve`]), any legs and sections (the plain
/// [`revolve`] of the first where the turn carries it onto the second within the fit). Where a
/// wall leans out over its bead the part's corner, the block behind both walls' planes
/// ([`corner_wedge`]), is cut from the piece. With the work its cut took.
pub(crate) fn wrap(
    ea: &CornerEnd,
    eb: &CornerEnd,
    w: &Wrap,
    cx: &mut Cx<'_>,
) -> Result<(Brep, u64), PieceFault> {
    let root = ea.end.root;
    let defect = || PieceFault::Frame;
    let [ja, jb] = w.floors;
    let floor_toe = *ea.end.feet.get(ja).ok_or_else(defect)?;
    let out = floor_toe - root;
    let x = (out - w.axis * out.dot(w.axis))
        .normalized()
        .ok_or_else(defect)?
        .as_vec();
    let frame = Frame::new(root, x.cross(w.axis), x).ok_or_else(defect)?;
    // `x` turned `angle` about the axis: the second end's half-plane
    let (sin, cos) = fmath::sin_cos(w.angle);
    let xb = x * cos + w.axis.cross(x) * sin;
    let from = wrap_end(ea, ja, root, w.axis, x, cx)?;
    let piece = if w.plain {
        let turn = Turn::Partial {
            from: 0.0,
            to: w.angle,
        };
        revolve(&from, &frame, turn, cx)
            .map_err(PieceFault::Make)?
            .body
    } else {
        let to = wrap_end(eb, jb, root, w.axis, xb, cx)?;
        blended_revolve(&from, &to, &frame, w.angle, cx)
            .map_err(PieceFault::Make)?
            .body
    };
    let Some(([na, nb], reach)) = w.corner else {
        return Ok((piece, 0));
    };
    let wedge = corner_wedge(root, na, nb, reach, cx)?;
    let done = boolean(&piece, &wedge, BooleanOp::Subtract, cx).map_err(PieceFault::Boolean)?;
    Ok((done.body, done.report.work))
}

/// The block of a part's outside corner at `at` between two planar walls of unit normals
/// `na` and `nb` (toward their beads, out of the part; the pin's `corner_wedge`): every
/// point behind both walls' planes within `reach` of their line, along that line `reach`
/// either way.
fn corner_wedge(
    at: Point3,
    na: Vec3,
    nb: Vec3,
    reach: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, PieceFault> {
    let e = na.cross(nb).normalized().ok_or(PieceFault::Frame)?.as_vec();
    // each wall's direction square to the corner's line, into the part along it
    let mut ta = e.cross(na);
    if ta.dot(nb) > 0.0 {
        ta = -ta;
    }
    let mut tb = e.cross(nb);
    if tb.dot(na) > 0.0 {
        tb = -tb;
    }
    let x = ta.normalized().ok_or(PieceFault::Frame)?.as_vec();
    let frame = Frame::new(at - e * reach, e, x).ok_or(PieceFault::Frame)?;
    let y = e.cross(x);
    let flat = |v: Vec3| Point2::new(v.dot(x) * reach, v.dot(y) * reach);
    let corners = [Point2::new(0.0, 0.0), flat(ta), flat(ta + tb), flat(tb)];
    let sides = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&start, &end)| Segment::Line { start, end })
        .collect();
    let region =
        Region::new(sides, Vec::new(), cx.doc.resolution()).map_err(PieceFault::Profile)?;
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0 * reach));
    Ok(prism(core::slice::from_ref(&region), &frame, span, cx)
        .map_err(PieceFault::Make)?
        .body)
}

/// The centre of the circle through `a`, `b` and `c`; `None` where they are in a line.
fn circumcentre(a: Point2, b: Point2, c: Point2) -> Option<Point2> {
    let d = 2.0 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let (a2, b2, c2) = (
        a.x * a.x + a.y * a.y,
        b.x * b.x + b.y * b.y,
        c.x * c.x + c.y * c.y,
    );
    let ux = (a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d;
    let uy = (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d;
    Some(Point2::new(ux, uy))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::{CornerEnd, CornerWhy, Profile, Rod, WallCut, plan, turned_gap};
    use crate::OutsideCorner;
    use crate::foot::{EndReading, FIT};
    use scx_brep::FaceId;
    use scx_num::vector3d::{Point3, Vec3};

    fn profile(points: &[Point3], weights: &[f64]) -> Profile {
        Profile {
            root: Point3::new(0.0, 0.0, 0.0),
            points: points.to_vec(),
            weights: weights.to_vec(),
        }
    }

    /// Pin `a_profile_turned_onto_its_twin_meets_it`: a square wrap, the floor `z = 0`; the
    /// first bead's floor toe along `x` turned a quarter about `z` lands on the second's
    /// along `y`, the wall toe over the root stays, and an arc's middle point turns with
    /// them: the gap is rounding only. Other weights add their spread over the reach.
    #[test]
    fn a_profile_turned_onto_its_twin_meets_it() {
        let w = [1.0, 0.8, 1.0];
        let first = profile(
            &[
                Point3::new(5.0, 0.0, 0.0),
                Point3::new(3.0, 0.0, 3.0),
                Point3::new(0.0, 0.0, 5.0),
            ],
            &w,
        );
        let second = profile(
            &[
                Point3::new(0.0, 5.0, 0.0),
                Point3::new(0.0, 3.0, 3.0),
                Point3::new(0.0, 0.0, 5.0),
            ],
            &w,
        );
        let turned = first.turned(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            core::f64::consts::FRAC_PI_2,
        );
        let gap = turned_gap(&turned, &second);
        assert!(gap.is_some_and(|g| g < 1e-9), "{gap:?}");
        let heavier = profile(&second.points, &[1.0, 0.9, 1.0]);
        let gap = turned_gap(&turned, &heavier).unwrap_or(f64::INFINITY);
        let want = (0.9 / 0.8 - 1.0) * 5.0;
        assert!(gap >= want && gap < want + 1e-9, "{gap} {want}");
    }

    /// Pin `a_wall_foot_off_the_axis_and_low_is_caught_by_the_gap` (#18495): wall legs
    /// 0.01, the turned wall toe 0.0099 off the axis and so only 0.00141 above the root, the
    /// receiving one on the axis at 0.01. The offsets add to under the fit, but the toes are
    /// 0.0131 apart: refused by the gap.
    #[test]
    fn a_wall_foot_off_the_axis_and_low_is_caught_by_the_gap() {
        let low = (0.01_f64 * 0.01 - 0.0099 * 0.0099).sqrt();
        let turned = profile(
            &[Point3::new(0.01, 0.0, 0.0), Point3::new(-0.0099, 0.0, low)],
            &[],
        );
        let receiving = profile(
            &[Point3::new(0.01, 0.0, 0.0), Point3::new(0.0, 0.0, 0.01)],
            &[],
        );
        let gap = turned_gap(&turned, &receiving).unwrap_or(0.0);
        assert!(gap > FIT, "{gap}");
        assert!((gap - 0.0131).abs() < 1e-4, "{gap}");
    }

    /// A point in the block lies in it; one in front of the wall does not. Kept ahead, a
    /// point behind the vertex along the wall does not either; a rod's cut holds the points
    /// inside its cylinder near the corner only.
    #[test]
    fn a_point_lies_in_a_block_behind_its_wall_or_in_its_rod() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let cut = WallCut::new(o, Vec3::new(1.0, 0.0, 0.0), 1.0).unwrap();
        assert!(cut.holds(Point3::new(0.5, 1.9, -1.9), 0.0));
        assert!(!cut.holds(Point3::new(-0.1, 0.0, 0.0), 0.0));
        let [a, b] = cut
            .span_of(Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.0)
            .unwrap();
        assert_eq!([a, b], [5.0, 6.0]);
        let beside = cut.span_of(Point3::new(-5.0, 3.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.0);
        assert!(beside.is_none());
        let ahead = cut.ahead(Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let [a, b] = ahead
            .span_of(Point3::new(0.5, -5.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 0.0)
            .unwrap();
        assert_eq!([a, b], [5.0, 7.0]);
        assert!(ahead.holds(Point3::new(0.5, 1.9, -1.9), 0.0));
        assert!(!ahead.holds(Point3::new(0.5, -0.1, 0.0), 0.0));
        assert!(cut.ahead(Vec3::new(1.0, 0.0, 0.0)).is_none());
        let rod = Rod {
            origin: Point3::new(-10.0, 0.0, 5.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 10.0,
        };
        let cut = WallCut::inside(o, rod, 1.0).unwrap();
        assert!(cut.holds(Point3::new(-0.5, 0.5, 0.5), 0.0));
        assert!(!cut.holds(Point3::new(0.1, 0.0, 0.0), 0.0));
        assert!(!cut.holds(Point3::new(-0.5, 0.0, 1.5), 0.0));
        assert!(!cut.holds(Point3::new(-1.5, 1.5, 0.5), 0.0));
        // along x through the corner: the rod's wall at 0, the ball at -2
        let [a, b] = cut
            .span_of(Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.0)
            .unwrap();
        assert!(
            (a - 3.0).abs() < 1e-12 && (b - 5.0).abs() < 1e-12,
            "{a} {b}"
        );
        // up the axis's direction 0.5 in: the axial slab, -1 to 1
        let [a, b] = cut
            .span_of(Point3::new(-0.5, 0.0, -5.0), Vec3::new(0.0, 0.0, 1.0), 0.0)
            .unwrap();
        assert_eq!([a, b], [4.0, 6.0]);
    }

    /// The end at the origin of a flat bead of legs `l` along `away` on the floor `z = 0`
    /// (face 0), outside the part's square corner: its floor toe along `out`, its wall (face
    /// `wall`) toe `l` up and `lean` out over the bead along `out`. `flat` says whether the
    /// wall is read flat within the fit; it is a plane only with `plane`.
    fn end(away: Vec3, out: Vec3, wall: u32, lean: f64, plane: bool, flat: bool) -> CornerEnd {
        let l = 5.0;
        let o = Point3::new(0.0, 0.0, 0.0);
        let feet = [o + out * l, o + Vec3::new(0.0, 0.0, l) + out * lean];
        CornerEnd {
            joint: wall as usize,
            at_start: true,
            parts: [0, 0],
            legs: [l, l],
            straight: true,
            end: EndReading {
                root: o,
                away,
                feet,
                root_normals: [Vec3::new(0.0, 0.0, 1.0), -out],
                faces: [FaceId::from_raw(0), FaceId::from_raw(wall)],
                planar: [true, plane],
                flat: [true, flat],
                rods: [None, None],
                length: 25.0,
                rows: feet.iter().map(|p| [p.x, p.y, p.z, 1.0]).collect(),
            },
        }
    }

    /// The pin's `wrap_piece` under `CornerEnd::flat`: round a square outside corner (the
    /// part in `x, y >= 0`, beads along `+x` and `+y` outside its walls) a wall leaning out
    /// past the fit is cut behind both walls' planes, so each wall must be flat. A wall that
    /// is a B-spline proved flat within the fit wraps as a plane does, its corner cut; one
    /// not proved flat is refused as `WallNotPlane`. Leaning within the fit no wall is
    /// asked, and leaning away is refused first.
    #[test]
    fn a_wall_leaning_out_wraps_when_flat_within_the_fit_though_not_a_plane() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let corner = |lean: f64, plane: bool, flat: bool| {
            let ends = [
                end(x, -y, 1, lean, plane, flat),
                end(y, -x, 2, 0.0, true, true),
            ];
            plan(Point3::new(0.0, 0.0, 0.0), &ends, 0.0, OutsideCorner::Wrap).1
        };
        let lean = 4.0 * FIT;
        for (plane, flat) in [(true, true), (false, true)] {
            let p = corner(lean, plane, flat).unwrap_or_else(|why| panic!("{why:?}"));
            let [w] = &p.wraps[..] else {
                panic!("{} wraps", p.wraps.len())
            };
            assert!(w.corner.is_some() && w.lean.is_some(), "cut and told");
        }
        assert!(matches!(
            corner(lean, false, false),
            Err(CornerWhy::WallNotPlane)
        ));
        let p = corner(0.5 * FIT, false, false).unwrap_or_else(|why| panic!("{why:?}"));
        assert!(p.wraps.first().is_some_and(|w| w.corner.is_none()));
        assert!(matches!(
            corner(-lean, false, true),
            Err(CornerWhy::LeansAway)
        ));
    }

    /// Mitred, the two beads must be of one size on one plane floor, their walls square to it, their
    /// joints straight, and the first's section must turn onto the second's within the fit. One defect
    /// at a time, whichever end has it, and those with a limit just past it and just within.
    #[test]
    fn a_mitre_is_refused_for_the_one_thing_that_does_not_fit() {
        type Defect = fn(&mut CornerEnd, f64);
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let ends = || {
            [
                end(x, -y, 1, 0.0, true, true),
                end(y, -x, 2, 0.0, true, true),
            ]
        };
        let mitred = |ends: &[CornerEnd; 2]| {
            let made = plan(Point3::new(0.0, 0.0, 0.0), ends, 0.0, OutsideCorner::Mitre);
            made.1.map(|p| {
                assert!(p.wraps.is_empty() && p.smooth.is_empty());
                p.cuts.len()
            })
        };
        assert!(matches!(mitred(&ends()), Ok(2)));
        // legs of 5 on the floor and 7 on the wall: floor is held against floor and wall against wall,
        // whichever of its two supports an end names first
        let taller = |e: &mut CornerEnd| {
            e.legs[1] = 7.0;
            e.end.feet[1].z = 7.0;
            e.end.rows[1][2] = 7.0;
        };
        let wall_first = |e: &mut CornerEnd| {
            e.parts.reverse();
            e.legs.reverse();
            e.end.feet.reverse();
            e.end.root_normals.reverse();
            e.end.faces.reverse();
            e.end.planar.reverse();
            e.end.flat.reverse();
            e.end.rows.reverse();
        };
        let mut unequal = ends();
        unequal.iter_mut().for_each(taller);
        assert!(matches!(mitred(&unequal), Ok(2)));
        for k in [0, 1] {
            wall_first(&mut unequal[k]);
            assert!(matches!(mitred(&unequal), Ok(2)), "{k}");
        }
        let mut turned = ends();
        taller(&mut turned[0]);
        turned[1].legs[0] = 7.0;
        turned[1].end.feet[0] = Point3::new(-7.0, 0.0, 0.0);
        turned[1].end.rows[0][0] = -7.0;
        assert!(matches!(mitred(&turned), Err(CornerWhy::LegsDiffer)));
        // the leg on the floor alone, and on the wall alone
        let legs: [Defect; 2] = [|e, by| e.legs[0] += by, |e, by| e.legs[1] += by];
        let off_square: Defect = |e, by| e.end.feet[1] += e.end.root_normals[1] * -by;
        // a section whose toe on the wall or on the floor stands elsewhere, though the legs agree
        let sections: [Defect; 2] = [
            |e, by| e.end.rows[1][2] += by,
            |e, by| e.end.rows[0][0] += by,
        ];
        // the two walls are off square together
        let mut both = ends();
        for e in &mut both {
            off_square(e, 0.6 * FIT);
        }
        assert!(matches!(mitred(&both), Err(CornerWhy::WallNotSquare)));
        for k in [0, 1] {
            let with = |f: Defect, by: f64| {
                let mut e = ends();
                f(&mut e[k], by);
                mitred(&e)
            };
            for f in legs {
                assert!(matches!(with(f, 1.0), Err(CornerWhy::LegsDiffer)), "{k}");
            }
            assert!(matches!(
                with(off_square, 1.1 * FIT),
                Err(CornerWhy::WallNotSquare)
            ));
            assert!(matches!(with(off_square, 0.9 * FIT), Ok(2)), "{k}");
            for f in sections {
                assert!(
                    matches!(with(f, 1.1 * FIT), Err(CornerWhy::TurnedGap)),
                    "{k}"
                );
                assert!(matches!(with(f, 0.9 * FIT), Ok(2)), "{k}");
            }
            let bent: Defect = |e, _| e.straight = false;
            assert!(
                matches!(with(bent, 0.0), Err(CornerWhy::NotStraight)),
                "{k}"
            );
            let round: Defect = |e, _| e.end.planar[0] = false;
            assert!(
                matches!(with(round, 0.0), Err(CornerWhy::FloorNotPlane)),
                "{k}"
            );
        }
    }
}
