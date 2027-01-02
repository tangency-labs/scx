// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge — or the two ends of one circular arc — parted by a slot the
//! blend reaches past (row `PF7443`, slice 3).
//!
//! The pieces lie on one line, or one circle, between the same two surfaces, and the ends that
//! face each other lie on two flat walls of one opening. Where every line of the blend along the
//! edge meets both walls, each piece's blend ends on its wall and the ordinary blend is right.
//! Where one passes beside them, under the slot's floor or past its end, the two are one blend,
//! that of the whole edge with the slot cut through it. One piece picked alone stops at its end
//! ([`super::lone_piece`]).
//!
//! **Read from the geometry before any blend** ([`slots`]). Each pair of facing ends is read by its
//! own two asks, which are alike; what else the call asks does not matter to it. The opening is a
//! prism: from one wall to the other over floors that meet in straight edges of one direction, the
//! *run*. Its section square to the run is the floors' outline between the walls' lines, open where
//! the edge's faces lie over it, closed by the face it stands on or by a flat face across from its
//! floors. A flat face across from the floors, or leaning to the run, bounds the column too. Along
//! the run it ends at a flat face square to it, or comes out of the part, or, where it goes on past
//! the blend, the filling stops there. An opening of another shape is not read, and leaves the pieces
//! to the ordinary blend, whose ends lie on the walls; but one that is not read and has a hole in its
//! floor is refused by name. Over a hole in the floor or a step down that the blend does not reach the
//! filling lies and leaves it as it is; one that it reaches is that refusal.
//!
//! **Which chamfers are one** is told by what each takes on each side of the edge, not by how it was
//! asked: two lengths are the same from either piece where each lies on the face that the two pieces
//! share ([`super::BySide`]). How far a blend reaches is its larger length.
//!
//! **A floor that begins farther in** ([`Reader::step`], #4685) lies over the nearer floors, as behind a
//! deeper front. Under it a wedge of the part is left that the blend takes its share of. Where the blend
//! reaches such a floor, by a bound of its border, and it goes on past the blend, the filling goes down
//! past the blend round all that stands there. What hangs together with the floor is the part's own up to
//! the floor's level; what rises over that, or stands apart, is a post and is kept whole
//! ([`Slot::posts`]). A floor that ends before the blend does is a sill, which is a post too. Two such
//! floors count where one leads down from the other; else the blend is refused by name.
//! A slot whose floor is not read so is refused by name too, since ends on its walls would leave what the
//! blend reaches of it. Not where both ends are run on ([`crate::EndStyle::RunOn`]) and each piece is built on
//! over the floor after the blend ([`crate::crease::rising`]), or refused by that.
//!
//! **Where something stands in it** (a post on the floor, #3597), what counts at a convex edge is
//! whether the blend reaches it, in a slot that the blend passes under. Before what begins past the
//! blend, by the points read of it, the filling stops, whatever that is. What stands beside or over
//! the blend's section is filled round where the blend takes nothing of it. Else it is in the blend's
//! way, and each piece ends on its wall. Where the blend ends does not depend on its section: of one
//! that is neither a chamfer nor a circular round the triangle from the edge to the rails is asked,
//! which holds it, and what is not shown to stand clear of that as a whole is in the way ([`Takes`]). The
//! built blend alone does not tell: it may have been led round what stands out over the top, and on.
//!
//! **Beside a foot** an opening in which something stands is not filled, and the ends lie on the walls.
//! That leaves out what goes on over a ceiling lower than the blend, a window's: where the borders of
//! the edge's two faces lead to such a ceiling ([`Over`]), or it cannot be told, the blend is refused
//! by name; beside a round foot only where the ordinary blend does not refuse it itself, with the size
//! that fits ([`High`]).
//!
//! Which line or circle a piece lies on is told by its curve, or where that is held as neither, a
//! spline or an ellipse, by the two surfaces it lies between ([`Carrier::between`]).
//!
//! Whether two places are one is asked to a millionth of the gap ([`allowance`]). How deep a slot
//! is, whether the blend passes below its floor, and whether a face stops the opening or is one it
//! comes out through, to what is seen of a depth ([`resolved`]).
//!
//! **Built** as an opening the blend passes beside always is
//! ([`super::lone_piece::beside_openings`]): filled, blended, cut again.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, Loop, RegionId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::lone_piece::{BesideWhy, Feet, Forms, Side, about, allowance, resolved, widest};
use super::{
    FIND, MARGIN, Meter, PastOpening, Quadric, Step, alike_across, end_onward, faces_of, free_ends,
    reach_of,
};
use crate::carry_on::{stopped, stops};
use crate::insert::InsertError;
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, Size};

/// The points read of an edge ([`Reader::points`]).
const POINTS: u64 = 5;

/// The most floors read between two walls.
const FLOORS: usize = 16;

/// A slot between two picked pieces of one edge that the blend reaches past ([module docs](self)).
#[derive(Debug, Clone)]
pub(crate) struct Slot {
    /// One of the pieces, and the slot's wall it ends on.
    pub(super) edge: EdgeId,
    pub(super) wall: FaceId,
    /// That end of it.
    pub(super) v: VertexId,
    at: Point3,
    /// The walls and floors, from wall to wall.
    chain: Vec<FaceId>,
    /// The edge's two faces.
    sides: [FaceId; 2],
    bend: Bend,
    /// The section's plane, the run its normal, and the section.
    frame: Frame,
    section: Region,
    /// The filling's stretch along the run.
    levels: [f64; 2],
    /// Where the opening's own blend ends along the run at each open end where the column goes on
    /// past it; `None` at a closed or capped end.
    cut_levels: [Option<f64>; 2],
    /// The faces of the part that the opening comes out through at its open ends.
    exits: BTreeSet<FaceId>,
    /// The faces it comes out through, each with a point of it.
    lids: Vec<(FaceId, Point3)>,
    /// The opening's flat faces across from its floors, or leaning to the run: the filling stops
    /// at them, as it does at its walls.
    behind: Vec<(FaceId, Point3)>,
    /// The levels at which it stops within the opening.
    caps: Vec<f64>,
    /// A point of the opening past the end.
    beyond: Point3,
    reach: f64,
    /// How near the picks are found again on the filled part: a floor may lie less deep than places
    /// about the opening are matched to.
    fine: f64,
    /// Whether the blend goes on over a face that closes the opening above, where one that ends on
    /// the walls would be wrong.
    pub(super) over: bool,
    /// Whether the pieces lie on a circle ([`High`]).
    pub(super) round: bool,
    /// Whether the blend passes below the floors it was read along, not only below what lies behind.
    own: bool,
    /// What the blend takes beside the edge.
    takes: Takes,
    /// The flat floors that begin farther in, over the ones before them, and that the blend reaches: a point
    /// of each and its outward normal. What of the part lies under all of them there is no post.
    step: Vec<Level>,
    /// The opening read along another edge of its wall, where that gives a section too.
    other: Option<Box<Self>>,
}

/// A pair of pieces round a circle beside a foot whose blend is higher than the opening between them.
/// The ordinary blend refuses most of these with the size that fits, so it is asked, where a straight
/// pair is refused at once. A body it does make ends on the opening's walls and leaves out what goes on
/// over it: that is no answer.
#[derive(Debug, Clone, Copy)]
pub(crate) struct High {
    /// One of the pieces, and the opening's wall it ends on.
    pub(crate) edge: EdgeId,
    pub(crate) wall: FaceId,
    /// The two ends at the opening, that piece's and the other's.
    pub(crate) ends: [VertexId; 2],
}

impl High {
    /// The refusal in the place of a body that leaves out what goes on over the opening.
    pub(crate) const fn refused(self) -> InsertError {
        InsertError::BesideOpening {
            edge: self.edge,
            wall: self.wall,
            why: BesideWhy::NotBuilt,
        }
    }
}

/// What the pairs of facing ends come to: the slots that are read, and the round pairs whose blend is
/// higher than the opening.
pub(crate) type Pairs = (Vec<Slot>, Vec<High>);

/// The halvings that find where a border passes the rail.
const HALVES: u64 = 40;

/// How long two edges lie along each other, in resolutions, before they overlap.
const OVERLAP: f64 = 10.0;

/// What of a cosine is square, and of a sine is parallel.
const TRUE: f64 = 1e-12;

/// The splits in search of a dip of a border under the rail: up to 513 pieces visited, the first and
/// two of each split.
const DIPS: u32 = 256;

/// A border of a face's surface: the edge, the end it leads to, and the face across it.
type Border = (EdgeId, VertexId, FaceId);

/// Whether the blend beside a foot is higher than the opening at an end, as told by the borders of
/// one of the edge's faces.
#[derive(Debug, Clone, Copy)]
enum Over {
    /// They come to no ceiling before the blend's rail.
    Clear,
    /// They come to one: a face that looks back at the edge, whose border here leads on past the end.
    /// The blend goes on over it, where its end on the wall is none. The border, and the end of it
    /// farther on.
    Ceiling(EdgeId, VertexId),
    /// They part, or a part of them is not read: never taken for clear.
    Undecided,
}

/// Whether the face across a border looks back at the edge past the end ([`Reader::looks_back`]).
#[derive(Debug, Clone, Copy)]
enum Looks {
    /// Nowhere it was asked.
    Away,
    /// Somewhere past the end and below the rail.
    Back,
    /// The border may dip under the rail where it was not read.
    Unsure,
}

/// Whether a piece of a border dips under the rail ([`Reader::dip`]).
#[derive(Debug, Clone, Copy)]
enum Dip {
    /// Nowhere.
    None,
    /// Here, in parts of the border's interval.
    At(f64),
    /// Not settled.
    Unsure,
}

/// An end of a picked edge on a flat wall.
struct End<'a> {
    edge: EdgeId,
    v: VertexId,
    faces: [FaceId; 2],
    wall: FaceId,
    at: Point3,
    onward: Vec3,
    /// What the edge is asked.
    ask: &'a BlendAsk,
    /// What the edge lies on.
    on: Carrier,
}

impl End<'_> {
    /// Whether the two ask one blend, the first face of one going on as the first of the other, or,
    /// `turned`, as its second.
    fn alike(&self, o: &Self, turned: bool) -> bool {
        alike_across((self.ask, self.faces), (o.ask, o.faces), turned)
    }

    /// How far `p` lies from the edge in the section through it: across a line, or outward from a
    /// circle's axis there and along the axis.
    fn away(&self, p: Point3) -> Option<Vec3> {
        let v = p - self.at;
        let Carrier::Circle(c, z, _) = self.on else {
            return Some(v - self.onward * v.dot(self.onward));
        };
        let round = |p: Point3| (p - c) - z * (p - c).dot(z);
        let (own, here) = (round(self.at), round(p));
        let out = Vec3::from(here.normalized()?);
        Some(out * (here.length() - own.length()) + z * v.dot(z))
    }

    /// The `rail`'s share along the circle's axis and outward from it, each to its length: the way a
    /// height is measured in the section at any place round it. `None` beside a line.
    fn ways(&self, rail: Vec3) -> Option<(f64, f64)> {
        let Carrier::Circle(c, z, _) = self.on else {
            return None;
        };
        let own = self.at - c;
        let out = Vec3::from((own - z * own.dot(z)).normalized()?);
        let high = rail.length();
        Some((rail.dot(z) / high, rail.dot(out) / high))
    }

    /// How far `p` lies from the circle's centre, with its radius: what a height round it is worked
    /// from. Nothing beside a line.
    fn reach(&self, p: Point3) -> f64 {
        match self.on {
            Carrier::Circle(c, _, r) => p.distance(c) + r,
            _ => 0.0,
        }
    }

    /// How high `p` lies along the `rail`, in the section through it. Beside a line only what is across
    /// it counts: a rail that leans along it by a millionth is seen over a long gap.
    fn height(&self, p: Point3, rail: Vec3) -> Option<f64> {
        let Carrier::Circle(c, z, r) = self.on else {
            return Some(self.away(p)?.dot(rail) / rail.length());
        };
        let (up, far) = self.ways(rail)?;
        let v = p - c;
        let out = (v - z * v.dot(z)).length();
        Some(up * (p - self.at).dot(z) + far * (out - r))
    }
}

/// What an edge with a free end lies on.
#[derive(Debug, Clone, Copy)]
enum Carrier {
    /// A line: its direction on past the end, and how far the edge is seen off it.
    Line(Vec3, f64),
    /// A circle: its centre, axis and radius.
    Circle(Point3, Vec3, f64),
    /// Neither.
    Other,
}

impl Carrier {
    /// Of the edge `e` between `faces`, whose end at `at` runs on along `onward`: told by its curve, or
    /// where that is neither line nor circle by the faces ([`Self::between`]).
    fn of(
        (body, forms): (&Brep, &mut Forms),
        (e, faces): (EdgeId, [FaceId; 2]),
        (at, onward): (Point3, Vec3),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, InsertError> {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(Self::Other);
        };
        if let Curve::Circle(c) = curve {
            let f = c.frame();
            return Ok(Self::Circle(f.origin(), f.z().into(), c.radius().mm()));
        }
        let read = cx.promotes() || matches!(curve, Curve::Line(_));
        if read {
            let tol = cx.doc.resolution().approx().mm();
            if let Some((_, d)) = crate::flat::line_of(curve, *interval, tol) {
                let d = if d.dot(onward) < 0.0 { -d } else { d };
                return Ok(Self::Line(d, 0.0));
            }
        }
        // perf: the forms of the two faces of an edge held as another curve, each read once a call
        if let (Some(p), Some(q)) = (
            forms.quadric(body, faces[0], budget, cx)?,
            forms.quadric(body, faces[1], budget, cx)?,
        ) && let Some(on) = Self::between([p, q], (at, onward), |r| allowance(body, at, r, cx))
        {
            return Ok(on);
        }
        if read {
            return Ok(Self::Other);
        }
        // a free-form line that may not be read as one is known by its middle
        let middle = curve.point(interval.evaluate(0.5)) - at;
        let off = middle.cross(onward).length() - FIND * middle.length();
        Ok(Self::Line(onward, off))
    }

    /// The way on past the end at `at`, near `chord`: along the line, or the circle's tangent. The
    /// chord of an arc's first piece leans off it, and a blend's height taken square to that comes out
    /// too great.
    fn onward(&self, at: Point3, chord: Vec3) -> Vec3 {
        let d = match *self {
            Self::Line(d, _) => d,
            Self::Circle(c, z, _) => match z.cross(at - c).normalized() {
                Some(d) => d.into(),
                None => return chord,
            },
            Self::Other => return chord,
        };
        if d.dot(chord) < 0.0 { -d } else { d }
    }

    /// What two faces' surfaces meet in at `at`, however the edge there is held: the circle about the
    /// axis that both are round, or the line along both, the way of `onward`. `near` says how near two
    /// places are one over a length.
    fn between(
        [p, q]: [Quadric; 2],
        (at, onward): (Point3, Vec3),
        near: impl Fn(f64) -> f64,
    ) -> Option<Self> {
        let turned = |q: &Quadric| match *q {
            Quadric::Cone {
                origin,
                axis,
                radius,
                tan,
            } => Some((origin, axis, radius, tan)),
            Quadric::Plane { .. } => None,
        };
        if let Some((o, z, radius, tan)) = turned(&p).or_else(|| turned(&q)) {
            // by the surfaces, as a vertex may lie off them, and the edge's two ends must tell one
            // circle: at the height of the flat face, or of the end where there is none
            let level = |q: &Quadric| match *q {
                // on the axis: a face that leans a hair is at another height far off it
                Quadric::Plane { origin, normal } => (normal.cross(z).length() <= FIND)
                    .then(|| (origin - o).dot(normal) / z.dot(normal)),
                Quadric::Cone { .. } => None,
            };
            let h = level(&p)
                .or_else(|| level(&q))
                .unwrap_or_else(|| (at - o).dot(z));
            let (c, r) = (o + z * h, (radius + tan * h).abs());
            // the normals are not asked for: only whether each is round the axis
            let round = |q: &Quadric| round_side(q, (c, z), Vec3::ZERO, near(r)).is_some();
            if r > near(r) && round(&p) && round(&q) {
                return Some(Self::Circle(c, z, r));
            }
        }
        // a plane holds the line square to its normal, a cylinder the one along its axis
        let d = match [&p, &q] {
            [
                Quadric::Plane { normal: n, .. },
                Quadric::Plane { normal: m, .. },
            ] => Vec3::from(n.cross(*m).normalized()?),
            [Quadric::Cone { axis, tan: 0.0, .. }, other]
            | [other, Quadric::Cone { axis, tan: 0.0, .. }] => match other {
                Quadric::Plane { normal, .. } if normal.dot(*axis).abs() <= FIND => *axis,
                Quadric::Cone { axis: z, tan, .. }
                    if *tan == 0.0 && z.cross(*axis).length() <= FIND =>
                {
                    *axis
                }
                _ => return None,
            },
            _ => return None,
        };
        Some(Self::Line(if d.dot(onward) < 0.0 { -d } else { d }, 0.0))
    }
}

/// The way on from a piece's end to the next piece's.
#[derive(Debug, Clone, Copy)]
enum Way {
    /// Along a line.
    Line(Vec3),
    /// Round a circle about `axis` through `centre`, turning forward, over the angle `gap`.
    Turn {
        centre: Point3,
        axis: Vec3,
        gap: f64,
    },
}

impl Way {
    /// The point `t` along the way from `p`: a distance, or an angle.
    fn point(&self, p: Point3, t: f64) -> Point3 {
        match *self {
            Self::Line(d) => p + d * t,
            Self::Turn { centre, axis, .. } => {
                let (c, x, y) = Self::arms(p, centre, axis);
                c + x * fmath::cos(t) + y * fmath::sin(t)
            }
        }
    }

    /// The centre of the circle through `p`, and its arms to `p` and a quarter turn on.
    fn arms(p: Point3, centre: Point3, axis: Vec3) -> (Point3, Vec3, Vec3) {
        let c = centre + axis * (p - centre).dot(axis);
        (c, p - c, axis.cross(p - c))
    }

    /// How far along the way from `p` it meets the plane of normal `n` through `on`; of a
    /// circle's two places the one nearer the gap's middle. `None` where it does not.
    fn meets(&self, p: Point3, n: Vec3, on: Point3) -> Option<f64> {
        if let Self::Turn { centre, axis, .. } = *self {
            let (c, x, y) = Self::arms(p, centre, axis);
            let far = fmath::hypot(x.dot(n), y.dot(n));
            if (on - c).dot(n).abs() > far {
                return None;
            }
        }
        self.nearest(p, n, on)
    }

    /// [`Self::meets`], and where a circle turns back before the plane, the place it does.
    fn nearest(&self, p: Point3, n: Vec3, on: Point3) -> Option<f64> {
        let t = match *self {
            Self::Line(d) => (on - p).dot(n) / d.dot(n),
            Self::Turn { centre, axis, gap } => {
                let (c, x, y) = Self::arms(p, centre, axis);
                let (a, b, d) = (x.dot(n), y.dot(n), (on - c).dot(n));
                let (over, turn) = (d / fmath::hypot(a, b), fmath::atan2(b, a));
                if over.is_nan() {
                    return None;
                }
                let over = over.clamp(-1.0, 1.0);
                let open = fmath::atan2((1.0 - over * over).sqrt(), over);
                let middle = 0.5 * gap;
                [turn - open, turn + open]
                    .map(|t| middle + wrapped(t - middle))
                    .into_iter()
                    .min_by(|s, t| (s - middle).abs().total_cmp(&(t - middle).abs()))?
            }
        };
        t.is_finite().then_some(t)
    }

    /// Whether `p` lies on the way from `a` to `b`, clear of both.
    fn over(&self, a: Point3, b: Point3, p: Point3, tol: f64) -> bool {
        let clear = p.distance(a) > tol && p.distance(b) > tol;
        clear
            && match *self {
                Self::Line(_) => {
                    let (to, l) = (b - a, b.distance(a));
                    let along = (p - a).dot(to) / l;
                    (p - a).cross(to).length() <= tol * l && along > 0.0 && along < l
                }
                Self::Turn { centre, axis, gap } => {
                    let (c, x, y) = Self::arms(a, centre, axis);
                    let v = p - c;
                    let turn = fmath::atan2(v.dot(y), v.dot(x));
                    let turn = if turn < 0.0 {
                        turn + core::f64::consts::TAU
                    } else {
                        turn
                    };
                    v.dot(axis).abs() <= tol && (v.length() - x.length()).abs() <= tol && turn < gap
                }
            }
    }

    /// The least and greatest height along `a` from `o` on the way from `p` between `t0` and `t1`.
    fn heights(&self, p: Point3, [t0, t1]: [f64; 2], (o, a): (Point3, Vec3)) -> [f64; 2] {
        let h = |t: f64| (self.point(p, t) - o).dot(a);
        let mut out = [h(t0).min(h(t1)), h(t0).max(h(t1))];
        if let Self::Turn { centre, axis, .. } = *self {
            let (_, x, y) = Self::arms(p, centre, axis);
            let top = fmath::atan2(y.dot(a), x.dot(a));
            let middle = 0.5 * (t0 + t1);
            for t in [top, top + core::f64::consts::PI] {
                let t = middle + wrapped(t - middle);
                if t > t0.min(t1) && t < t0.max(t1) {
                    out = [out[0].min(h(t)), out[1].max(h(t))];
                }
            }
        }
        out
    }
}

/// An angle within half a turn of 0.
fn wrapped(t: f64) -> f64 {
    let turn = core::f64::consts::TAU;
    t - turn * (t / turn).round()
}

/// The faces about an opening as their forms, on one balance.
#[allow(clippy::struct_excessive_bools)] // independent readings of one opening
struct Reader<'a> {
    body: &'a Brep,
    forms: &'a mut Forms,
    budget: &'a mut Budget,
    /// Whether a face was read as the plane it only looks: free-form, where the operation may not
    /// promote it.
    guessed: bool,
    /// Whether the blend is seen to pass under a floor on the way from wall to wall.
    under: bool,
    /// Whether the blend of a foot goes on over a face that closes the opening above.
    over: bool,
    /// Whether something is seen to stand in the opening of a convex edge.
    stands: bool,
    /// Whether that opening has a face that does not stand in it, as a hole's in its floor: if it is not read
    /// and the blend passes under the floor, it may not be left to the ordinary blend.
    blocked: bool,
    /// Whether the blend reaches such a hole or step down, or comes too near it to tell.
    pit: bool,
    /// Whether the opening is read along a floor that begins farther in ([`Reader::step`]): its section goes
    /// down past the blend, and a face that leads down from the floor or the walls bounds nothing.
    lowered: bool,
    /// Whether a floor the blend reaches ends before it does, in a face that leads down: a sill, which stands
    /// in the blend's way as a post does.
    sill: bool,
    /// Where the blend being read begins on a straight convex edge between flat faces, and what it takes
    /// there.
    takes: Option<(Point3, Wedge)>,
}

impl<'a> Reader<'a> {
    /// Nothing read yet.
    const fn new(body: &'a Brep, forms: &'a mut Forms, budget: &'a mut Budget) -> Self {
        Self {
            body,
            forms,
            budget,
            guessed: false,
            under: false,
            over: false,
            stands: false,
            blocked: false,
            pit: false,
            lowered: false,
            sill: false,
            takes: None,
        }
    }
}

impl Reader<'_> {
    /// The face's form; a free-form one that may not be read as a simpler one stands for the plane
    /// its edges lie on, marked in `guessed`: no geometry comes of it.
    fn form(&mut self, f: FaceId, near: f64, cx: &Cx<'_>) -> Step<Quadric> {
        let known = self.forms.quadric(self.body, f, self.budget, cx)?;
        if known.is_some() || cx.promotes() || !Forms::is_net(self.body, f) {
            return Ok(known);
        }
        let points = self.border(f, cx)?;
        let Some(&origin) = points.first() else {
            return Ok(None);
        };
        let Some(normal) = self.out(f, origin, cx)? else {
            return Ok(None);
        };
        let flat = points
            .iter()
            .all(|p| (*p - origin).dot(normal).abs() <= near + FIND * p.distance(origin));
        self.guessed |= flat;
        Ok(flat.then_some(Quadric::Plane { origin, normal }))
    }

    /// Whether the ceilings `found` past `end` all look out along the edge, as the top of the part does.
    fn look_out(
        &mut self,
        end: &End<'_>,
        found: &[(FaceId, Over)],
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for (f, over) in found {
            let Over::Ceiling(e, _) = over else { continue };
            let body = self.body;
            let Some(edge) = body.edge(*e) else {
                return Ok(false);
            };
            let at = edge.start().point();
            for g in edge.fins().map(|x| x.face).filter(|g| g != f) {
                if self
                    .out(g, at, cx)?
                    .is_none_or(|n| n.dot(end.onward) <= FIND)
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The outward normal at the foot of `p`.
    fn out(&mut self, f: FaceId, p: Point3, cx: &Cx<'_>) -> Step<Vec3> {
        match scx_bodyq::outward_normal_near(self.body, f, p, self.budget, cx.stop) {
            Ok(n) => Ok(n),
            Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
            Err(_) => Ok(None),
        }
    }

    /// The ends and middles of the face's edges.
    fn border(&mut self, f: FaceId, cx: &Cx<'_>) -> Result<Vec<Point3>, InsertError> {
        let mut out = Vec::new();
        self.along_border(f, cx, |p| out.push(p))?;
        Ok(out)
    }

    /// Gives `take` the ends and middles of the face's edges, one after the other: a unit a point,
    /// paid before an edge is read, and the stop looked at there.
    fn along_border(
        &mut self,
        f: FaceId,
        cx: &Cx<'_>,
        mut take: impl FnMut(Point3),
    ) -> Result<(), InsertError> {
        let body = self.body;
        let loops = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
        for u in loops.flat_map(Loop::uses) {
            self.pay(POINTS, cx)?;
            self.points(u.edge().id()).into_iter().for_each(&mut take);
        }
        Ok(())
    }

    /// Charges `work` and looks at the stop.
    fn pay(&mut self, work: u64, cx: &Cx<'_>) -> Result<(), InsertError> {
        self.budget.charge(work)?;
        cx.stop.check()?;
        Ok(())
    }

    /// The faces of an edge, a unit a fin.
    fn faces(&mut self, e: EdgeId, cx: &Cx<'_>) -> Result<Vec<FaceId>, InsertError> {
        let fins = self.body.edge(e).map_or(0, |e| e.fins().len());
        self.pay(1 + fins as u64, cx)?;
        Ok(faces_of(self.body, e))
    }

    /// Points along an edge, its ends first.
    fn points(&self, e: EdgeId) -> Vec<Point3> {
        points_of(self.body, e)
    }

    /// The direction of an edge seen straight.
    fn straight(&self, e: EdgeId, near: f64) -> Option<Vec3> {
        let points = self.points(e);
        let (&a, &b) = (points.first()?, points.get(1)?);
        let d: Vec3 = (b - a).normalized()?.into();
        points
            .iter()
            .all(|p| (*p - a).cross(d).length() <= near)
            .then_some(d)
    }

    /// The edges of a face and the face across each.
    fn across(&mut self, f: FaceId, cx: &Cx<'_>) -> Result<Vec<(EdgeId, FaceId)>, InsertError> {
        let body = self.body;
        let loops = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let mut out: Vec<(EdgeId, FaceId)> = Vec::new();
        for e in loops.flat_map(Loop::uses).map(|u| u.edge().id()) {
            let faces = self.faces(e, cx)?;
            if seen.insert(e) {
                out.extend(faces.into_iter().filter(|g| *g != f).map(|g| (e, g)));
            }
        }
        Ok(out)
    }
}

/// [`Reader::points`] of the edge `e` of `body`.
fn points_of(body: &Brep, e: EdgeId) -> Vec<Point3> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let ends = edge.ends().into_iter();
    let mut out: Vec<Point3> = ends
        .filter_map(|v| body.vertex(v))
        .map(scx_brep::Vertex::point)
        .collect();
    if let EdgeShape::Curve { curve, interval } = edge.shape() {
        out.extend([0.25, 0.5, 0.75].map(|t| curve.point(interval.evaluate(t))));
    }
    out
}

/// What a blend takes beside a straight convex edge between two flat faces, in the section square to it:
/// from the edge to its two rails, bounded by the chord between them or by the round's circle.
#[derive(Debug, Clone, Copy)]
struct Wedge {
    rails: [Vec3; 2],
    round: bool,
}

impl Wedge {
    /// Whether the section of the `ask` is a circle's, or a chord; `None` where it is neither.
    const fn is_round(ask: &BlendAsk) -> Option<bool> {
        match (&ask.size, ask.section) {
            (Size::Chamfer(_), _) | (Size::Radius(_), Section::Chord) => Some(false),
            (Size::Radius(_), Section::Circle) => Some(true),
            _ => None,
        }
    }

    /// The shares of the two rails in `v`, from the edge, added: less than 1 before the chord.
    fn share([r0, r1]: [Vec3; 2], v: Vec3) -> f64 {
        let across = r0.cross(r1);
        (v.cross(r1).dot(across) + r0.cross(v).dot(across)) / across.dot(across)
    }

    /// Whether the blend takes the place `v` from the edge, that lies under both faces: by more than
    /// `fine` before the chord, and by more than `past` outside a round's circle. Beside a rail the circle
    /// runs along the face: a place a thousandth before the rail is out of it by far less.
    fn takes(&self, v: Vec3, fine: f64, past: f64) -> bool {
        let [r0, r1] = self.rails;
        let before = Self::share(self.rails, v) < 1.0 - fine / r0.length().min(r1.length());
        if !(before && self.round) {
            return before;
        }
        // the circle touches both faces at the rails, which are of one length
        let across = r0.cross(r1);
        let v = v - across * (v.dot(across) / across.dot(across));
        let centre = (r0 + r1) * (r0.dot(r0) / (r0.dot(r0) + r0.dot(r1)));
        (v - centre).length() > (r0 - centre).length() + past
    }
}

/// What tells whether a blend takes something of what stands in its slot ([`Slot::cuts`]).
#[derive(Debug, Clone)]
enum Takes {
    /// A chamfer's or a round's own section between flat faces: asked at points here, and between them of
    /// the blend once it is built.
    Section(Wedge),
    /// Of any other section between flat faces the two rails: the triangle to them holds it.
    Within([Vec3; 2]),
    /// Between other faces: what the blend takes, as a solid of its own.
    Swept(Swept),
    /// Not told.
    Untold,
}

impl Takes {
    /// Of the `ask`, of the size `reach`, by the outline of its section: the `corners` [`about`] gives at
    /// `sides`, along `way`. Between two `flat` faces along a line the triangle alone is asked.
    fn of(
        ask: &BlendAsk,
        (sides, corners, reach): (&[Side; 2], &[Vec3], f64),
        (way, flat): (Way, bool),
    ) -> Self {
        let Some(rails) = rails(sides, corners) else {
            return Self::Untold;
        };
        match Wedge::is_round(ask) {
            Some(round) if flat => Self::Section(Wedge { rails, round }),
            None if flat => Self::Within(rails),
            round => {
                let to = if matches!(sides[0], Side::Flat(_)) {
                    2
                } else {
                    3
                };
                let (first, second) = corners.split_at(to.min(corners.len()));
                let centre = if round == Some(true) {
                    let Some(out) = sides[0].out(rails[0]) else {
                        return Self::Untold;
                    };
                    Some(rails[0] - out * reach)
                } else {
                    None
                };
                Self::Swept(Swept {
                    way,
                    first: first.to_vec(),
                    second: second.to_vec(),
                    centre,
                })
            }
        }
    }

    /// The section, or the triangle that holds it, between flat faces.
    fn wedge(&self) -> Option<Wedge> {
        match *self {
            Self::Section(wedge) => Some(wedge),
            Self::Within(rails) => Some(Wedge {
                rails,
                round: false,
            }),
            Self::Swept(_) | Self::Untold => None,
        }
    }
}

/// What a blend takes along its edge, or more where its section is neither a chord nor a circle: the
/// outline from the edge to both rails, swept along the edge's line or turned about its circle's axis.
#[derive(Debug, Clone)]
struct Swept {
    way: Way,
    /// From the edge along one side to its rail, and from there on along the other side to its rail, the
    /// edge left out: places seen from the edge, of a polygon that holds both sides.
    first: Vec<Vec3>,
    second: Vec<Vec3>,
    /// The middle of a round's circle; `None` for the chord.
    centre: Option<Vec3>,
}

impl Swept {
    /// The solid, where the edge passes `at`, and along a line as `far` as what it is asked about; `None`
    /// where it is not made.
    fn solid(&self, at: Point3, far: f64, meter: &mut Meter, cx: &mut Cx<'_>) -> Step<Brep> {
        // along a line its normal; about an axis outward from it, and along it
        let frame = match self.way {
            Way::Line(d) => {
                let out = self.first.last().and_then(|r| r.normalized());
                out.and_then(|x| Frame::new(at, d, x.into()))
            }
            Way::Turn { centre, axis, .. } => {
                let (_, arm, _) = Way::arms(at, centre, axis);
                Frame::new(centre, arm.cross(axis), arm)
            }
        };
        let Some(frame) = frame else {
            return Ok(None);
        };
        let (o, x, y) = (frame.origin(), frame.x().into(), frame.y().into());
        let flat = |v: Vec3| {
            let v = at + v - o;
            Point2::new(v.dot(x), v.dot(y))
        };
        let there: Vec<Point2> = self.first.iter().map(|v| flat(*v)).collect();
        let mut back: Vec<Point2> = self.second.iter().rev().map(|v| flat(*v)).collect();
        back.extend(there.first());
        let (Some(&from), Some(&to)) = (there.last(), back.first()) else {
            return Ok(None);
        };
        let lines = |of: &[Point2]| -> Vec<Segment> {
            let pairs = of.iter().zip(of.iter().skip(1));
            pairs.map(|(a, b)| Segment::line(*a, *b)).collect()
        };
        let mut outline = lines(&there);
        outline.push(match self.centre.map(flat) {
            Some(c) => {
                let turn = (from - c).cross(to - c);
                let sense = if turn > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(c, from, to, sense)
            }
            None => Segment::line(from, to),
        });
        outline.extend(lines(&back));
        match self.way {
            Way::Line(_) => meter.prism(&frame, outline, Vec::new(), [-far, far], cx),
            Way::Turn { .. } => meter.ring(&frame, outline, cx),
        }
    }
}

/// How far each of `points` lies out of the material behind the form `q`, whose outward normal at
/// `at` is `n`: the least and the greatest.
pub(super) fn out_of(q: &Quadric, (at, n): (Point3, Vec3), points: &[Point3]) -> [f64; 2] {
    let far = |p: Point3| match *q {
        Quadric::Plane { origin, .. } => (p - origin).dot(n),
        Quadric::Cone {
            origin,
            axis,
            radius,
            tan,
        } => {
            let off = |p: Point3| {
                let v = p - origin;
                let h = v.dot(axis);
                ((v - axis * h), h)
            };
            let way = if off(at).0.dot(n) < 0.0 { -1.0 } else { 1.0 };
            let (r, h) = off(p);
            way * (r.length() - radius - tan * h) / (1.0 + tan * tan).sqrt()
        }
    };
    points
        .iter()
        .map(|p| far(*p))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
            [lo.min(x), hi.max(x)]
        })
}

/// Which ends of the picked edges are asked to stop there, and from which the blend is built on up after it is made.
#[derive(Clone, Copy)]
pub(crate) struct Styles<'a> {
    pub(crate) stops_at: AtEnd<'a>,
    pub(crate) built_on: AtEnd<'a>,
}

/// The slots between picked pieces of one edge that their blend reaches past
/// ([module docs](self)). A pair is read by its own two asks, one constant size and section;
/// what else the call asks, and at what size, does not matter to it. `spent` is what the reading of
/// the lone ends took of the same limit; `style` tells the ends asked to stop, and those the blend is built on from.
///
/// # Errors
///
/// [`InsertError::BesideOpening`] where the faces about such a slot are free-form and may not be
/// read as simpler ones, a spent budget and a stop.
pub(crate) fn slots(
    body: &Brep,
    (asks, style): (&[BlendAsk], Styles<'_>),
    forms: &mut Forms,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Pairs, InsertError> {
    // read off the topology, so that a blend of closed or joined edges pays nothing more
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let free = free_ends(body, &picked);
    if free.is_empty() {
        return Ok(Pairs::default());
    }
    let ask_of: BTreeMap<EdgeId, &BlendAsk> = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (*e, a)))
        .collect();
    let picked: BTreeSet<EdgeId> = picked.into_iter().collect();
    let mut budget = cx.budget();
    let found = read_all(
        body,
        (&ask_of, &picked, free),
        style,
        forms,
        (spent, &mut budget),
        cx,
    );
    cx.scratch.note_charged(budget.used().saturating_sub(spent));
    found
}

/// What [`free_ends`] gives of an end.
type Free = (EdgeId, VertexId, [FaceId; 2], FaceId);

/// The slots at the `free` ends of the `picked` edges, on `budget`, of which `spent` is gone.
///
/// # Errors
///
/// As [`slots`].
fn read_all(
    body: &Brep,
    (ask_of, picked, free): (&BTreeMap<EdgeId, &BlendAsk>, &BTreeSet<EdgeId>, Vec<Free>),
    style: Styles<'_>,
    forms: &mut Forms,
    (spent, budget): (u64, &mut Budget),
    cx: &Cx<'_>,
) -> Result<Pairs, InsertError> {
    budget.charge(spent)?;
    let mut ends: Vec<End<'_>> = Vec::with_capacity(free.len());
    for (edge, v, faces, wall) in free {
        // a spline is read a pole at a time to see whether it is a line; any other curve at once
        let poles = match body.edge(edge).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            }) => 1 + n.points().len() as u64,
            _ => 0,
        };
        budget.charge(poles)?;
        cx.stop.check()?;
        if let (Some(ask), Some((at, onward, _))) = (ask_of.get(&edge), end_onward(body, edge, v)) {
            let on = Carrier::of((body, forms), (edge, faces), (at, onward), &mut *budget, cx)?;
            ends.push(End {
                edge,
                v,
                faces,
                wall,
                at,
                onward: on.onward(at, onward),
                ask,
                on,
            });
        }
    }
    let pairs = pairs(body, &ends, budget, cx)?;
    let slots = read_pairs(body, (&pairs, picked, style.built_on), forms, budget, cx)?;
    let paired: BTreeSet<(EdgeId, VertexId)> = pairs
        .iter()
        .flat_map(|(a, b, _)| [(a.edge, a.v), (b.edge, b.v)])
        .collect();
    for end in ends.iter().filter(|e| !paired.contains(&(e.edge, e.v))) {
        open_end(body, (end, picked), style.stops_at, forms, budget, cx)?;
    }
    Ok(slots)
}

/// The pairs of `ends` asked alike that face each other across a gap in one line or circle, no
/// other end between them, with the way over the gap; each once, in the order of `ends`.
///
/// # Errors
///
/// A spent budget and a stop.
#[allow(clippy::type_complexity)]
fn pairs<'e, 'a>(
    body: &Brep,
    ends: &'e [End<'a>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(&'e End<'a>, &'e End<'a>, Way)>, InsertError> {
    let mut out = Vec::new();
    let mut seen: BTreeSet<[usize; 2]> = BTreeSet::new();
    for (i, a) in ends.iter().enumerate() {
        let Some(reach) = reach_of(&a.ask.size) else {
            continue;
        };
        // the next end along the line, or round the circle the way `a` runs on, whoever asked it
        // and whichever wall it lies on: one farther on is across a piece of the edge
        // perf: PF7443: a few products per other end, a unit each
        let mut next: Option<(f64, usize, &End<'_>, Way)> = None;
        for (j, b) in ends.iter().enumerate().filter(|(j, _)| *j != i) {
            budget.charge(1)?;
            cx.stop.check()?;
            let Some(way) = way(body, a, b, reach, cx) else {
                continue;
            };
            let length = match way {
                Way::Line(_) => a.at.distance(b.at),
                Way::Turn { gap, .. } => gap,
            };
            if next.is_none_or(|(l, ..)| length < l) {
                next = Some((length, j, b, way));
            }
        }
        if let Some((_, j, b, way)) = next
            && (b.edge != a.edge || matches!(way, Way::Turn { .. }))
            && b.wall != a.wall
            && [false, true].into_iter().any(|t| a.alike(b, t))
            && seen.insert([i.min(j), i.max(j)])
        {
            out.push((a, b, way));
        }
    }
    Ok(out)
}

/// Two ends that face each other, and the way from one to the other.
type Facing<'a> = (&'a End<'a>, &'a End<'a>, Way);

/// What is asked of an end of an edge.
type AtEnd<'a> = &'a dyn Fn(EdgeId, VertexId) -> bool;

/// The slots of `pairs` that are read ([`Reader::slot`]).
///
/// # Errors
///
/// As [`slots`].
fn read_pairs(
    body: &Brep,
    (pairs, picked, built_on): (&[Facing<'_>], &BTreeSet<EdgeId>, AtEnd<'_>),
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Pairs, InsertError> {
    let (mut found, mut high) = Pairs::default();
    for &(a, b, way) in pairs {
        let Some(reach) = reach_of(&a.ask.size) else {
            continue;
        };
        let mut reader = Reader::new(body, forms, budget);
        let slot = reader.slot((a, b, way), reach, cx)?;
        // one that is read, and one the blend passes under whose ends along the run are not (a
        // floor that steps): the ordinary blend would stop at either wall, and may end wrong
        if reader.guessed && (slot.is_some() || reader.under) {
            return Err(InsertError::BesideOpening {
                edge: a.edge,
                wall: a.wall,
                why: BesideWhy::FreeForm,
            });
        }
        // so it would where a slot is not read for a hole in its floor
        // (run on, each piece is built on from there over the floor, or refused by that)
        let joined = built_on(a.edge, a.v) && built_on(b.edge, b.v);
        if reader.blocked && reader.under && slot.is_none() && !joined {
            return Err(InsertError::BesideOpening {
                edge: a.edge,
                wall: a.wall,
                why: if reader.pit {
                    BesideWhy::HoleInFloor
                } else {
                    BesideWhy::NotBuilt
                },
            });
        }
        // the ordinary blend ends on the two walls' planes and leaves out what lies over the
        // opening: a wrong body, so an opening that is not read is named. Across a piece nobody
        // picked each ends on its wall
        let round = matches!(way, Way::Turn { .. });
        if reader.over && (round || slot.is_none()) {
            let near = allowance(body, a.at, reach, cx);
            if !reader.piece_between(a, (b.at, way), (picked, near), cx)? {
                let one = High {
                    edge: a.edge,
                    wall: a.wall,
                    ends: [a.v, b.v],
                };
                if !round {
                    return Err(one.refused());
                }
                high.push(one);
            }
        }
        let over = reader.over;
        found.extend(slot.map(|s| Slot { over, round, ..s }));
    }
    Ok((found, high))
}

/// An end no picked piece faces across two walls, at an opening that runs out past the edge's own
/// end, or that one flat face bounds on both sides: under a ceiling the blend is higher than, where
/// the edge's other face goes on past the end, it would go on over it. That is not built, and an
/// end on the wall would leave it out. An edge that goes on past the opening is a piece picked
/// alone, which ends on its wall.
///
/// # Errors
///
/// [`InsertError::BesideOpening`] at such an end, a spent budget and a stop.
fn open_end(
    body: &Brep,
    (end, picked): (&End<'_>, &BTreeSet<EdgeId>),
    stops_at: AtEnd<'_>,
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let d = end.onward;
    let Some(reach) = reach_of(&end.ask.size).filter(|_| !matches!(end.on, Carrier::Other)) else {
        return Ok(());
    };
    let near = allowance(body, end.at, reach, cx);
    let fine = resolved(body, end.at, reach, cx);
    let mut reader = Reader::new(body, forms, budget);
    // perf: PF11232: at each free end of a line or circle two normals; the rest beside a foot only
    let (Some(n0), Some(n1)) = (
        reader.out(end.faces[0], end.at, cx)?,
        reader.out(end.faces[1], end.at, cx)?,
    ) else {
        return Ok(());
    };
    // the first face, on the left of its use of the edge, lies before the second beside a foot
    // perf: PF11232: every free end comes here, so only fins past an edge's usual two are paid
    let fins = body.edge(end.edge).map(scx_brep::Edge::fins);
    let more = fins.as_ref().map_or(0, |f| f.len().saturating_sub(2));
    reader.pay(more as u64, cx)?;
    let sense = fins
        .into_iter()
        .flatten()
        .find(|f| f.face == end.faces[0])
        .map(|f| f.sense);
    let starts = body.edge(end.edge).map(|e| e.ends()[0] == end.v);
    let (Some(sense), Some(starts)) = (sense, starts) else {
        return Ok(());
    };
    // `d` runs on past the end: back along the edge from its start
    let along = (sense, if starts { -d } else { d });
    if into_face(body, end.faces[0], n0, along).is_none_or(|v| v.dot(n1) <= FIND) {
        return Ok(());
    }
    let Some(Quadric::Plane { .. }) = reader.form(end.wall, near, cx)? else {
        return Ok(());
    };
    let Some(n) = reader.out(end.wall, end.at, cx)? else {
        return Ok(());
    };
    if n.dot(end.onward) <= FIND {
        return Ok(());
    }
    let Some((sides, rails)) = reader.rails_at(end, [n0, n1], near, cx)? else {
        return Ok(());
    };
    let square = |a: Vec3, b: Vec3| a.dot(b).abs() <= TRUE;
    let thin = (matches!(end.on, Carrier::Line(..))
        && matches!(end.ask.section, Section::Circle)
        && matches!(sides, [Side::Flat(_), Side::Flat(_)])
        && square(n0, n1)
        && square(n0, d)
        && square(n1, d)
        && n.cross(d).length() <= TRUE)
        .then(|| thin_strip(body, (end.at, reach), cx))
        .flatten();
    let found = reader.ceilings(end, (n, rails), (None, thin), (near, fine), cx)?;
    if found.is_empty() || reader.goes_on_at_once(end, near, cx)? {
        return Ok(());
    }
    match character(body, end.edge, reach, reader.budget, cx.stop) {
        Ok(Character::Sharp(Bend::Concave)) => {}
        Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
        Ok(_) | Err(_) => return Ok(()),
    }
    // the level face an end stops on, a slope of the part's own top beside it: that looks out, and is no ceiling
    // (row PF12983)
    // perf: PF12983: only at an end that would be refused, the reading of its rise
    if stops_at(end.edge, end.v) && reader.look_out(end, &found, cx)? {
        let at = (end.edge, end.edge, end.v);
        let mut flats = crate::flat::Flats::default();
        let rise = crate::crease::rising::at(body, end.ask, at, &mut flats, reader.budget, cx)?;
        if rise.is_some_and(|r| r.slope) {
            return Ok(());
        }
    }
    for (f, over) in found {
        if let Over::Ceiling(e, to) = over
            && reader.resumes(end, (f, e, to), (picked, near), cx)?
        {
            return Ok(());
        }
    }
    Err(InsertError::BesideOpening {
        edge: end.edge,
        wall: end.wall,
        why: BesideWhy::NotBuilt,
    })
}

/// Whether `p` is within `near` of the circle about `z` through the centre `c`, in its plane and off
/// its axis.
fn on_circle(p: Point3, (c, z, r): (Point3, Vec3, f64), near: f64) -> bool {
    let v = p - c;
    let h = v.dot(z);
    h.abs() <= near && ((v - z * h).length() - r).abs() <= near
}

/// How far under a round's top a flat ceiling may lie for the strip of the round over it to be none
/// ([`thin_strip`]).
#[derive(Debug, Clone, Copy)]
struct Thin {
    /// Below this the strip is thinner than the resolution.
    wide: f64,
    /// Up to this the strip's cap on the end's wall is sound.
    long: f64,
}

/// [`Thin`] for a round of radius `r` beside a square, straight foot at `at` (row `PF11232`). At `d`
/// under its top the round stands `w = r - sqrt(r^2 - d^2)` off the wall, so the strip is thinner than
/// the resolution `T` all along where `d^2 < T (2 r - T)`, for `r > T`; less the rounding of `d`, as
/// one that may be as wide is not left out. The strip's cap on the end's wall lies between two edges
/// `d` long, which `scx_check` calls an overlap where they are longer than ten times the resolution
/// (`EdgesOverlap`), and up to that not: main's bodies are clean at that very length and not a float
/// past it.
fn thin_strip(body: &Brep, (at, r): (Point3, f64), cx: &Cx<'_>) -> Option<Thin> {
    let [doc, own] = [cx.doc.resolution(), body.resolution()].map(|r| r.zone().mm());
    let t = doc.min(own);
    let rounding = super::ROUNDING * (at.to_vec().length() + r);
    (r > t).then(|| Thin {
        wide: (t * (2.0 * r - t)).sqrt() - rounding,
        long: OVERLAP * t,
    })
}

/// The circle two faces meet in at `at` (along `onward`), where they do ([`Carrier::between`]).
pub(super) fn circle_between(
    faces: [Quadric; 2],
    at: (Point3, Vec3),
    near: f64,
) -> Option<(Point3, Vec3, f64)> {
    match Carrier::between(faces, at, |_| near)? {
        Carrier::Circle(c, axis, r) => Some((c, axis, r)),
        _ => None,
    }
}

/// The section of `q` in the plane through the circle's axis: flat where `q` is round the axis or
/// square to it.
pub(super) fn round_side(
    q: &Quadric,
    (centre, axis): (Point3, Vec3),
    n: Vec3,
    near: f64,
) -> Option<Side> {
    let about = match *q {
        Quadric::Plane { normal, .. } => normal.cross(axis).length() <= FIND,
        Quadric::Cone {
            origin, axis: z, ..
        } => z.cross(axis).length() <= FIND && (origin - centre).cross(axis).length() <= near,
    };
    about.then_some(Side::Flat(n))
}

/// The rails among the `corners` [`about`] gives: the last of each side.
fn rails(sides: &[Side; 2], corners: &[Vec3]) -> Option<[Vec3; 2]> {
    let first = if matches!(sides[0], Side::Flat(_)) {
        1
    } else {
        2
    };
    Some([*corners.get(first)?, *corners.last()?])
}

/// The way into the face `f` from one of its borders, at a point where `out` points out of its
/// material and its loop's use of the edge, by `sense`, has the edge run along `t`: a use has the
/// face on its left seen from the front.
fn into_face(body: &Brep, f: FaceId, out: Vec3, (sense, t): (Sense, Vec3)) -> Option<Vec3> {
    let solid = body.face(f)?.shell(FaceSide::Front).region().is_solid();
    let left = out.cross(t);
    Some(if solid == (sense == Sense::Forward) {
        -left
    } else {
        left
    })
}

/// The way from the end `a` to the end `b` of a piece of the same line or circle, facing it;
/// `None` where they are not such.
fn way(body: &Brep, a: &End<'_>, b: &End<'_>, reach: f64, cx: &Cx<'_>) -> Option<Way> {
    let gap = b.at - a.at;
    let near = allowance(body, a.at, gap.length() + reach, cx);
    match (a.on, b.on) {
        (Carrier::Circle(c, z, r), Carrier::Circle(d, y, s)) => {
            if c.distance(d) > near || z.cross(y).length() > FIND || (r - s).abs() > near {
                return None;
            }
            let forward = |p: Point3, d: Vec3| z.cross(p - c).dot(d) > 0.0;
            if forward(a.at, a.onward) == forward(b.at, b.onward) {
                return None;
            }
            let axis = if forward(a.at, a.onward) { z } else { -z };
            let (x, y) = (a.at - c, axis.cross(a.at - c));
            let to = b.at - c;
            let turn = fmath::atan2(to.dot(y), to.dot(x));
            let gap = if turn < 0.0 {
                turn + core::f64::consts::TAU
            } else {
                turn
            };
            Some(Way::Turn {
                centre: c,
                axis,
                gap,
            })
        }
        (Carrier::Line(d, off), Carrier::Line(f, by)) => (off.max(by) <= near
            && gap.dot(d) > near
            && gap.cross(d).length() <= near
            && d.cross(f).length() <= FIND
            && d.dot(b.onward) < 0.0)
            .then_some(Way::Line(d)),
        _ => None,
    }
}

/// A flat wall: its outward normal and a point of it.
type Flat = (Vec3, Point3);

/// One of the edge's faces: its form, and its outward normal at the edge.
type Sided = (Quadric, Vec3);

/// A floor, or the wall the walk over them ends on: the face, the edge it is met in, its form.
type Floor = (FaceId, EdgeId, Quadric);

/// A floor that begins farther in ([`Reader::step`]): the run it is met along, the walk over it to the other
/// wall, and its plane.
type Farther = (Vec3, Vec<Floor>, Level);

/// The plane of a floor that begins farther in.
#[derive(Debug, Clone, Copy)]
struct Level {
    /// A point of it, and its outward normal.
    on: Point3,
    n: Vec3,
    /// The run it goes in along, and how far the blend reaches along that, from the edge.
    run: Vec3,
    need: [f64; 2],
}

impl Level {
    /// Whether `p`, seen from the edge at `at`, lies past the blend along the run.
    fn is_past(&self, p: Point3, at: Point3, fine: f64) -> bool {
        let h = (p - at).dot(self.run);
        h < self.need[0] - fine || h > self.need[1] + fine
    }
}

/// The filling's end on one side of the blend, along the run.
#[derive(Default)]
struct Stop {
    /// Flat faces square to the run that close the opening there.
    closed: Vec<f64>,
    /// Faces it comes out through there.
    out: Vec<(FaceId, Point3)>,
    /// Those it meets past the blend.
    past: Vec<(FaceId, Point3)>,
    /// How far past the blend the first begins of what else is met there.
    stands: Option<f64>,
}

/// What a face is to the filling of a convex edge's opening ([`Reader::amid`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Amid {
    /// The filling stops before it or goes round it.
    Stands,
    /// A pit's, a hole in the floor or a step down, that the blend does not reach: the filling lies over
    /// it and leaves it as it is.
    Under,
    /// Not told.
    Unread,
}

impl Stop {
    /// Whether the filling can stop before what begins `by` past the blend: halfway there, it is to end
    /// more than `fine` from the blend and from what stands there.
    fn fits(by: f64, fine: f64) -> bool {
        by > 2.0 * fine
    }

    /// Has the filling stop, below or above, before what begins `by` past the blend there; `false` where
    /// it begins too near for that ([`Self::fits`]).
    fn before([low, high]: [&mut Self; 2], by: [f64; 2], fine: f64) -> bool {
        let [below, above] = by;
        let (end, by) = if above > below {
            (high, above)
        } else {
            (low, below)
        };
        let fits = Self::fits(by, fine);
        if fits {
            end.stands = Some(end.stands.map_or(by, |d| d.min(by)));
        }
        fits
    }
}

impl Reader<'_> {
    /// The slot between two facing ends, where the blend reaches past it; `None` where it is not
    /// read or every line of the blend meets both walls.
    fn slot(
        &mut self,
        (a, b, way): (&End<'_>, &End<'_>, Way),
        reach: f64,
        cx: &Cx<'_>,
    ) -> Step<Slot> {
        let body = self.body;
        let span = a.at.distance(b.at) + reach;
        // how near two places are one, which grows with the gap; and what is seen of a depth,
        // which does not: a slot a thousandth deep, or a blend a thousandth under its floor, is
        // one however long
        let near = allowance(body, a.at, span, cx);
        let fine = resolved(body, a.at, span, cx);
        // round a circle each end by itself, as the opening's other wall may be none that is read here
        if matches!(way, Way::Turn { .. }) {
            self.over = self.over_at(a, b.wall, (near, fine), cx)?
                || self.over_at(b, a.wall, (near, fine), cx)?;
        }
        // two flat walls the edge's line comes out of the material through
        let mut walls: [Flat; 2] = [(Vec3::ZERO, Point3::ORIGIN); 2];
        for (to, end) in walls.iter_mut().zip([a, b]) {
            let (Some(Quadric::Plane { .. }), Some(n)) = (
                self.form(end.wall, near, cx)?,
                self.out(end.wall, end.at, cx)?,
            ) else {
                return Ok(None);
            };
            if n.dot(end.onward) <= FIND {
                return Ok(None);
            }
            *to = (n, end.at);
        }
        // the edge's faces, the same two on both sides, and the section between them
        let mut faces: Vec<Sided> = Vec::with_capacity(2);
        let mut sides: Vec<Side> = Vec::with_capacity(2);
        for f in a.faces {
            let (Some(q), Some(n)) = (self.form(f, near, cx)?, self.out(f, a.at, cx)?) else {
                return Ok(None);
            };
            // a face round the circle's axis is cut in a line by the plane through it
            let side = match way {
                Way::Line(d) => Side::of(&q, d, a.at, n),
                Way::Turn { centre, axis, .. } => round_side(&q, (centre, axis), n, near),
            };
            let Some(side) = side else { return Ok(None) };
            faces.push((q, n));
            sides.push(side);
        }
        let mut one = |f: FaceId, g: FaceId| -> Result<bool, InsertError> {
            Ok(f == g
                || matches!((self.form(f, near, cx)?, self.form(g, near, cx)?), (Some(p), Some(q))
                    if p.same(&q, near, span)))
        };
        let ([f0, f1], [g0, g1]) = (a.faces, b.faces);
        let in_order = one(f0, g0)? && one(f1, g1)?;
        if !(in_order || (one(f0, g1)? && one(f1, g0)?)) {
            return Ok(None);
        }
        // the same lengths on the other sides are another blend, which ends on its wall
        if !a.alike(b, !in_order) {
            return Ok(None);
        }
        // one surface to a millionth of the gap, and no step between the pieces that is seen
        let steps = faces.iter().any(|(q, n)| {
            let [lo, hi] = out_of(q, (a.at, *n), &[b.at]);
            hi > fine || lo < -fine
        });
        if steps {
            return Ok(None);
        }
        let Ok(sides) = <[Side; 2]>::try_from(sides) else {
            return Ok(None);
        };
        let bend = match character(body, a.edge, reach, self.budget, cx.stop) {
            Ok(Character::Sharp(bend)) => bend,
            Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
            Ok(_) | Err(_) => return Ok(None),
        };
        let Some(size) = Feet::of(a.ask, a.edge, a.faces, &sides) else {
            return Ok(None);
        };
        let Some(corners) = about(&sides, a.onward, size, bend) else {
            return Ok(None);
        };
        let reach = widest(size, &corners);
        // what goes on over a ceiling is left out by a blend that ends on the walls
        if bend == Bend::Concave
            && matches!(way, Way::Line(_))
            && let Some(rails) = rails(&sides, &corners)
        {
            // `b` may name the two faces the other way round
            let [r0, r1] = rails;
            let of_b = if in_order { rails } else { [r1, r0] };
            for (end, rails, other) in [(a, rails, b), (b, of_b, a)] {
                for along in end.faces.into_iter().zip(rails) {
                    let to = Some(other.wall);
                    self.over = self.over
                        || !matches!(
                            self.over_along(end, along, (to, None), (near, fine), cx)?,
                            Over::Clear
                        );
                }
            }
        }
        // the walk from wall to wall, over each edge of the first
        let (mut readings, mut told): (Vec<Slot>, _) = (Vec::new(), None);
        let starts = self.across(a.wall, cx)?;
        let flat_rails = rails(&sides, &corners).filter(|_| {
            bend == Bend::Convex
                && matches!(way, Way::Line(_))
                && matches!(sides, [Side::Flat(_), Side::Flat(_)])
        });
        let takes = Takes::of(
            a.ask,
            (&sides, &corners, reach),
            (way, flat_rails.is_some()),
        );
        self.takes = takes.wedge().map(|wedge| (a.at, wedge));
        // a floor that begins farther in, over what lies before it, and that the blend reaches there
        // perf: #4685: at a wall with more than one border along a run, the walk over each that begins
        // farther in; the heights of a floor's border where that leads to the other wall at once
        let mut steps: Vec<Farther> = Vec::new();
        if let Some(wedge) = takes.wedge() {
            for &(e, _) in &starts {
                let Some(run) = self.straight(e, near) else {
                    continue;
                };
                if run.dot(walls[1].0).abs() > FIND
                    || !self.is_farther(e, (a, run), &starts, (near, fine), cx)?
                {
                    continue;
                }
                let Some((chain, on)) = self.step(
                    (a, b, way),
                    (e, run, &starts),
                    (wedge, &corners, &walls),
                    (near, fine),
                    cx,
                )?
                else {
                    continue;
                };
                let known = |c: &[Floor]| c.first().map(|c| c.0) == chain.first().map(|c| c.0);
                if !steps.iter().any(|(_, c, _)| known(c)) {
                    steps.push((run, chain, on));
                }
            }
        }
        if !steps.is_empty() && !self.sill {
            self.lowered = true;
            let mut read = None;
            if let Some(step) = self.one_step(&steps, fine, cx)? {
                for (run, chain, _) in &steps {
                    read = self.prism(
                        (a, way, &corners),
                        (&walls, &faces, bend),
                        (*run, chain),
                        (reach, near, fine),
                        cx,
                    )?;
                    if let Some(read) = &mut read {
                        (read.takes, read.step) = (takes, step);
                        break;
                    }
                }
            }
            // the ordinary blend would leave what it reaches of the floor
            (self.under, self.blocked) = (true, true);
            return Ok(read);
        }
        for &(e, _) in &starts {
            let Some(run) = self.straight(e, near) else {
                continue;
            };
            if run.dot(walls[1].0).abs() > FIND {
                continue;
            }
            // what stands against the wall farther in has edges there too
            if bend == Bend::Convex && self.is_farther(e, (a, run), &starts, (near, fine), cx)? {
                continue;
            }
            if let Some((_, guessed)) = told {
                self.guessed = guessed;
            }
            let Some(chain) = self.chain((a, b, way), (e, run, bend), (near, fine), cx)? else {
                continue;
            };
            // where it takes nothing under the floors each piece ends on its wall
            if let Some(wedge) = takes.wedge()
                && !self.reaches_under(&chain, (a, wedge), fine, cx)?
            {
                continue;
            }
            let read = self.prism(
                (a, way, &corners),
                (&walls, &faces, bend),
                (run, &chain),
                (reach, near, fine),
                cx,
            )?;
            let Some(read) = read else { continue };
            // no geometry comes of a guess that the first one does without
            if self.guessed && told.is_some_and(|(_, guessed)| !guessed) {
                continue;
            }
            // what the first reading tells of the opening holds: the others are for one in which
            // something stands
            told.get_or_insert((self.under, self.guessed));
            readings.push(Slot {
                takes: takes.clone(),
                ..read
            });
        }
        if let Some((under, guessed)) = told {
            (self.under, self.guessed) = (under, guessed);
        }
        // round a circle one along the floors the blend passes below comes first: along another the
        // opening is filled no farther than to them
        if matches!(way, Way::Turn { .. }) {
            readings.sort_by_key(|s| !s.own);
        }
        // each with the one after it
        Ok(readings.into_iter().rev().fold(None, |other, s| {
            Some(Slot {
                other: other.map(Box::new),
                ..s
            })
        }))
    }

    /// Whether a piece of `end`'s edge that is not `picked` lies between it and the end at `to`, along
    /// `way`.
    fn piece_between(
        &mut self,
        end: &End<'_>,
        (to, way): (Point3, Way),
        (picked, near): (&BTreeSet<EdgeId>, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let on = |p: Point3| {
            p.distance(end.at).min(p.distance(to)) <= near || way.over(end.at, to, p, near)
        };
        // perf: PF11232: every edge of the part, only where the blend goes over a ceiling
        for e in self.body.edges().map(scx_brep::Edge::id) {
            if !picked.contains(&e) && self.is_piece(end, e, on, near, cx)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the points of the edge `e` are all `on` the way of `end`'s edge, and it lies between
    /// the same two surfaces.
    fn is_piece(
        &mut self,
        end: &End<'_>,
        e: EdgeId,
        on: impl Fn(Point3) -> bool,
        near: f64,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        self.pay(POINTS, cx)?;
        let points = self.points(e);
        if points.is_empty() || !points.iter().all(|p| on(*p)) {
            return Ok(false);
        }
        let size = points
            .iter()
            .map(|p| p.distance(end.at))
            .fold(near, f64::max);
        let mut same = [false; 2];
        for f in self.faces(e, cx)? {
            for (same, own) in same.iter_mut().zip(end.faces) {
                *same = *same || self.one_surface(f, own, (near, size), cx)?;
            }
        }
        Ok(same == [true; 2])
    }

    /// Whether two faces lie on one surface, as seen over `size`.
    fn one_surface(
        &mut self,
        f: FaceId,
        g: FaceId,
        (near, size): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        if f == g {
            return Ok(true);
        }
        let (p, q) = (self.form(f, near, cx)?, self.form(g, near, cx)?);
        Ok(matches!((p, q), (Some(p), Some(q)) if p.same(&q, near, size)))
    }

    /// The one border of the surface of `f` that goes on from its border `from` at `v`: an edge with
    /// that surface on one side of it. `None` where there is none or more than one, or it has not two
    /// faces. A step as low as the resolution is a step, not one surface.
    fn border_from(
        &mut self,
        f: FaceId,
        (v, from): (VertexId, EdgeId),
        by: (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<Option<Border>, InsertError> {
        let body = self.body;
        let mut next = None;
        for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            if e.id() == from {
                continue;
            }
            // a seam has one face, and a line that parts the surface has it on both sides
            let faces = self.faces(e.id(), cx)?;
            let mut on = 0;
            let mut across = None;
            for g in &faces {
                if self.one_surface(*g, f, (0.5 * by.0, by.1), cx)? {
                    on += 1;
                } else {
                    across = Some(*g);
                }
            }
            if on == 0 || (on == faces.len() && e.fins().len() > 1) {
                continue;
            }
            let (Some(across), 2, None) = (across, faces.len(), next) else {
                return Ok(None);
            };
            let to = e.ends().into_iter().find(|w| *w != v).unwrap_or(v);
            next = Some((e.id(), to, across));
        }
        Ok(next)
    }

    /// Whether the surface of the face `f` has border points past the free end `end`, along the edge
    /// and past the plane of its wall, whose outward normal is `n`, as a plate about a window does,
    /// though the window may part it in two faces. One that ends with the edge, a wing beside a step,
    /// or with a wall at a slant to it, the flat underside of two roofs, bears no blend past it.
    fn goes_past(
        &mut self,
        end: &End<'_>,
        (f, n): (FaceId, Vec3),
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let mut found = [false; 2];
        // perf: PF11232: every border point of the part, only where the blend may go over a ceiling
        for g in self.body.faces().map(scx_brep::Face::id) {
            self.pay(1, cx)?;
            let (mut past, mut size) = ([false; 2], near);
            self.along_border(g, cx, |p| {
                for (past, way) in past.iter_mut().zip([end.onward, n]) {
                    *past |= (p - end.at).dot(way) > fine;
                }
                size = size.max(p.distance(end.at));
            })?;
            let more = found.iter().zip(past).any(|(found, past)| past && !found);
            if more && self.one_surface(g, f, (near, size), cx)? {
                found = [found[0] || past[0], found[1] || past[1]];
                if found == [true; 2] {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The section of the edge's two faces at `end`, whose outward normals there are `normals`, and in it
    /// the rails of a blend in the foot between them. `None` where a face is none that is read.
    #[allow(clippy::type_complexity)]
    fn rails_at(
        &mut self,
        end: &End<'_>,
        normals: [Vec3; 2],
        near: f64,
        cx: &Cx<'_>,
    ) -> Step<([Side; 2], [Vec3; 2])> {
        let mut sides: Vec<Side> = Vec::with_capacity(2);
        for (f, n) in end.faces.into_iter().zip(normals) {
            let Some(q) = self.form(f, near, cx)? else {
                return Ok(None);
            };
            let side = match end.on {
                Carrier::Circle(c, z, _) => round_side(&q, (c, z), n, near),
                _ => Side::of(&q, end.onward, end.at, n),
            };
            let Some(side) = side else { return Ok(None) };
            sides.push(side);
        }
        let Ok(sides) = <[Side; 2]>::try_from(sides) else {
            return Ok(None);
        };
        let rails = Feet::of(end.ask, end.edge, end.faces, &sides)
            .and_then(|by| about(&sides, end.onward, by, Bend::Concave))
            .and_then(|corners| rails(&sides, &corners));
        Ok(rails.map(|rails| (sides, rails)))
    }

    /// The ceilings that a blend beside a foot is higher than past `end`, on a wall of the outward normal
    /// `n`: each with the one of the edge's faces along whose border it lies, or what is not told of it
    /// ([`Self::over_along`], with its `limits`). One along a face counts where both faces go on past the
    /// end: where one of them ends at the wall the blend ends there too (row PF11232).
    fn ceilings(
        &mut self,
        end: &End<'_>,
        (n, rails): (Vec3, [Vec3; 2]),
        limits: (Option<FaceId>, Option<Thin>),
        by: (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<Vec<(FaceId, Over)>, InsertError> {
        let ([f0, f1], [r0, r1]) = (end.faces, rails);
        let mut found = Vec::with_capacity(2);
        for (f, rail, other) in [(f0, r0, f1), (f1, r1, f0)] {
            let over = self.over_along(end, (f, rail), limits, by, cx)?;
            if !matches!(over, Over::Clear)
                && self.goes_past(end, (f, n), by, cx)?
                && self.goes_past(end, (other, n), by, cx)?
            {
                found.push((f, over));
            }
        }
        Ok(found)
    }

    /// Whether the blend in a foot round a circle is higher than the opening past `end`, on whose far
    /// side the edge goes on from the wall `other` ([`Self::ceilings`]). Only a flat wall is asked: a
    /// hole's goes on up through the blend (#38102).
    fn over_at(
        &mut self,
        end: &End<'_>,
        other: FaceId,
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(reach) = reach_of(&end.ask.size) else {
            return Ok(false);
        };
        let [f, g] = end.faces;
        let (Some(Quadric::Plane { .. }), Some(n), Some(n0), Some(n1)) = (
            self.form(end.wall, near, cx)?,
            self.out(end.wall, end.at, cx)?,
            self.out(f, end.at, cx)?,
            self.out(g, end.at, cx)?,
        ) else {
            return Ok(false);
        };
        if n.dot(end.onward) <= FIND {
            return Ok(false);
        }
        match character(self.body, end.edge, reach, self.budget, cx.stop) {
            Ok(Character::Sharp(Bend::Concave)) => {}
            Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
            Ok(_) | Err(_) => return Ok(false),
        }
        let Some((_, rails)) = self.rails_at(end, [n0, n1], near, cx)? else {
            return Ok(false);
        };
        let found = self.ceilings(end, (n, rails), (Some(other), None), (near, fine), cx)?;
        Ok(!found.is_empty())
    }

    /// Whether the blend beside a foot, with its `rail` from the edge on the face `f`, is higher than
    /// the opening at `end` ([`Over`]): the borders of the face's surface are followed from the end
    /// until they come down to the edge again, lead off the other way or come round. The wall `other`,
    /// on which a blend across the opening ends, is none over it, once they have been over the rail; nor
    /// is a flat ceiling square to the face no more than `thin` under the rail ([`thin_strip`]): the
    /// strip over it is left out, and a lower one is looked for farther on. Round a circle a border is a
    /// side of the opening only where the way to it has led on past the end: one that is reached back
    /// along the pick, a rim's or the wall at the pick's other end, is not, though it lies ahead across
    /// the opening too.
    fn over_along(
        &mut self,
        end: &End<'_>,
        (f, rail): (FaceId, Vec3),
        (other, thin): (Option<FaceId>, Option<Thin>),
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<Over, InsertError> {
        let (body, high) = (self.body, rail.length());
        let up = |p: Point3| end.height(p, rail);
        let place = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
        let (mut v, mut from) = (end.v, end.edge);
        let mut seen = BTreeSet::from([end.edge]);
        let mut been_over = false;
        // whether the border before this one lies on the end's wall
        let mut from_wall = false;
        let round = matches!(end.on, Carrier::Circle(..));
        // how far the borders have led on past the end, all told
        let mut led = 0.0;
        loop {
            let Some(here) = place(v) else {
                return Ok(Over::Undecided);
            };
            let by = (near, here.distance(end.at) + high);
            let Some((e, to, across)) = self.border_from(f, (v, from), by, cx)? else {
                return Ok(Over::Undecided);
            };
            if !seen.insert(e) {
                return Ok(Over::Clear);
            }
            let Some(there) = place(to) else {
                return Ok(Over::Undecided);
            };
            let (Some(low), Some(top)) = (up(here), up(there)) else {
                return Ok(Over::Undecided);
            };
            let on = self.leads_on(end, e, (here, there), cx)?;
            let behind = round && f64::max(led, led + on) <= fine;
            led += on;
            let back = -on;
            let runs_back = back > top - low + fine;
            // the end's own wall is what the blend ends on, however it leans
            been_over |= low >= high - fine;
            let facing = match other.filter(|_| been_over) {
                Some(other) => self.one_surface(across, other, by, cx)?,
                None => false,
            };
            let absorbed = match thin {
                // the strip's cap stands on the end's wall, from the ceiling's corner there
                Some(thin) if !from_wall || high - low <= thin.long => {
                    self.absorbed(end, (e, across), (rail, thin.wide), cx)?
                }
                _ => false,
            };
            let on_wall = self.one_surface(across, end.wall, by, cx)?;
            from_wall = on_wall;
            let looks = if facing || absorbed || on_wall || behind {
                Looks::Away
            } else {
                self.looks_back(end, (e, across), (rail, fine), cx)?
            };
            if !matches!(looks, Looks::Away) {
                // a ceiling leads on over the opening; a face that looks back all along the pick, a
                // groove's far wall or a step, is where the support itself ends
                if back < -fine {
                    return Ok(match looks {
                        Looks::Back => Over::Ceiling(e, to),
                        _ => Over::Undecided,
                    });
                }
                if runs_back {
                    return Ok(Over::Clear);
                }
            }
            // one that comes down to the edge again bounds the opening, and one that leads off the
            // other way, or from the end rather back along the pick than away from it, is no side of
            // it. Over the rail they are followed on: a ceiling may fall below it farther on
            let down = v != end.v && top <= fine;
            if down || top < -fine || (v == end.v && runs_back) {
                return Ok(Over::Clear);
            }
            (v, from) = (to, e);
        }
    }

    /// How far the border `e` leads on past the end from `here` to `there`: along the edge's line, or
    /// round its circle's axis, the way round that it takes. Round a circle the turn is summed over eighths
    /// of the border's parameter, each taken as less than half a turn. That holds where the parameter runs
    /// about as the arc does; a spline may run through more than half a turn in one eighth, and is
    /// misread then.
    fn leads_on(
        &mut self,
        end: &End<'_>,
        e: EdgeId,
        (here, there): (Point3, Point3),
        cx: &Cx<'_>,
    ) -> Result<f64, InsertError> {
        let Carrier::Circle(c, z, r) = end.on else {
            return Ok((there - here).dot(end.onward));
        };
        self.pay(8, cx)?;
        let mut way = vec![here];
        if let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(e).map(scx_brep::Edge::shape)
        {
            // eighths of a border no longer than a turn stay under a half turn each, where its parameter
            // runs evenly
            let at = |t: f64| curve.point(interval.evaluate(t));
            let back = at(1.0).distance(here) < at(0.0).distance(here);
            way.extend((1..8).map(|i| {
                let t = f64::from(i) / 8.0;
                at(if back { 1.0 - t } else { t })
            }));
        }
        way.push(there);
        let turned: f64 = way
            .iter()
            .zip(way.iter().skip(1))
            .map(|(a, b)| {
                let (a, b) = (*a - c, *b - c);
                let (a, b) = (a - z * a.dot(z), b - z * b.dot(z));
                fmath::atan2(a.cross(b).dot(z), a.dot(b))
            })
            .sum();
        let sense = z.cross(end.at - c).dot(end.onward);
        Ok(r * if sense < 0.0 { -turned } else { turned })
    }

    /// Whether the face `across` is a flat ceiling square to the rail and everywhere along its border
    /// `e` less than `wide` under it, whatever their recorded accuracies leave open.
    fn absorbed(
        &mut self,
        end: &End<'_>,
        (e, across): (EdgeId, FaceId),
        (rail, wide): (Vec3, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let (Some(face), Some(edge)) = (self.body.face(across), self.body.edge(e)) else {
            return Ok(false);
        };
        let flat = matches!(face.surface(), scx_surface::Surface::Plane(_));
        if !flat {
            return Ok(false);
        }
        let wide = wide
            - face.accuracy().map_or(0.0, |a| a.length().mm())
            - edge.accuracy().map_or(0.0, |a| a.acc.length().mm());
        let Some(n) = self.out(across, end.at, cx)? else {
            return Ok(false);
        };
        self.pay(POINTS, cx)?;
        let high = rail.length();
        Ok(n.dot(rail) < 0.0
            && n.cross(rail).length() <= TRUE * high
            && self
                .points(e)
                .into_iter()
                .all(|p| end.height(p, rail).is_some_and(|h| high - h < wide)))
    }

    /// Whether the face `across` looks back at the edge somewhere along its border `e` past the end and
    /// below the rail: a flat one at any such point, a round one at the points read of it, in each dip
    /// under the rail between them ([`Self::dip`]) and just under the rail where it passes it.
    fn looks_back(
        &mut self,
        end: &End<'_>,
        (e, across): (EdgeId, FaceId),
        (rail, fine): (Vec3, f64),
        cx: &Cx<'_>,
    ) -> Result<Looks, InsertError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(Looks::Away);
        };
        let high = rail.length();
        let up = |p: Point3| {
            let (v, h) = (end.away(p)?, end.height(p, rail)?);
            (h < high - fine).then_some((v, h))
        };
        // on a circle everything but the end itself is past it
        let past = |p: Point3| match end.on {
            Carrier::Circle(..) => p.distance(end.at) > fine,
            _ => (p - end.at).dot(end.onward) > fine,
        };
        self.pay(POINTS, cx)?;
        let mut places: Vec<(f64, Option<(Vec3, f64)>)> = [0.0, 0.25, 0.5, 0.75, 1.0]
            .map(|t| (t, up(curve.point(interval.evaluate(t)))))
            .to_vec();
        let mut unsure = false;
        for t in [0.0, 0.25, 0.5, 0.75] {
            let over = |t: f64| places.iter().any(|(s, p)| *s == t && p.is_none());
            if !(over(t) && over(t + 0.25)) {
                continue;
            }
            match self.dip(end, (curve, *interval), [t, t + 0.25], (rail, fine), cx)? {
                Dip::None => {}
                Dip::At(t) => places.push((t, up(curve.point(interval.evaluate(t))))),
                Dip::Unsure => unsure = true,
            }
        }
        places.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut below_rail: Vec<(f64, Vec3, f64)> = places
            .iter()
            .filter_map(|(t, p)| p.map(|(v, h)| (*t, v, h)))
            .collect();
        for pair in places.windows(2) {
            let &[(t0, p0), (t1, p1)] = pair else {
                continue;
            };
            if p0.is_some() == p1.is_some() {
                continue;
            }
            // the border passes the rail there
            let (mut below, mut above) = if p0.is_some() { (t0, t1) } else { (t1, t0) };
            self.pay(HALVES, cx)?;
            for _ in 0..HALVES {
                let t = 0.5 * (below + above);
                if up(curve.point(interval.evaluate(t))).is_some() {
                    below = t;
                } else {
                    above = t;
                }
            }
            if let Some((v, h)) = up(curve.point(interval.evaluate(below))) {
                below_rail.push((below, v, h));
            }
        }
        let mut at: Vec<(f64, Vec3)> = below_rail
            .into_iter()
            .filter(|(t, _, h)| *h > fine && past(curve.point(interval.evaluate(*t))))
            .map(|(t, v, _)| (t, v))
            .collect();
        if matches!(
            self.body.face(across).map(scx_brep::Face::surface),
            Some(scx_surface::Surface::Plane(_))
        ) {
            at.truncate(1);
        }
        for (t, away) in at {
            let p = curve.point(interval.evaluate(t));
            if let Some(n) = self.out(across, p, cx)?
                && n.dot(away) < -FIND * away.length()
            {
                return Ok(Looks::Back);
            }
        }
        Ok(if unsure { Looks::Unsure } else { Looks::Away })
    }

    /// Whether the piece `[a, b]` of a border (in parts of its interval), over the rail at both ends,
    /// dips under it between them. Its hull shows that it does not, all of it over the rail by more than
    /// its own rounding and the height's, or it is halved until a point under the rail is met; what
    /// neither shows in [`DIPS`] splits is unsure.
    fn dip(
        &mut self,
        end: &End<'_>,
        (curve, interval): (&Curve, Extent1d),
        piece: [f64; 2],
        (rail, fine): (Vec3, f64),
        cx: &Cx<'_>,
    ) -> Result<Dip, InsertError> {
        let high = rail.length();
        let least = high - fine;
        let mut todo = vec![piece];
        let mut read = 0;
        while let Some([a, b]) = todo.pop() {
            self.pay(1, cx)?;
            let mid = 0.5 * (a + b);
            let p = curve.point(interval.evaluate(mid));
            if end.height(p, rail).is_some_and(|h| h < least) {
                return Ok(Dip::At(mid));
            }
            // the height over the hull is least at one of its corners where it is linear or falls
            // outward from an axis; where it rises outward it is no less than along the way out here
            let rises = end.ways(rail).filter(|(_, far)| *far > 0.0);
            let height = |q: Point3| {
                let (Some((up, far)), Carrier::Circle(c, z, r)) = (rises, end.on) else {
                    return end.height(q, rail);
                };
                let v = p - c;
                let out = Vec3::from((v - z * v.dot(z)).normalized()?);
                Some(up * (q - end.at).dot(z) + far * ((q - c).dot(out) - r))
            };
            let mut low = f64::INFINITY;
            let (from_t, to_t) = (interval.evaluate(a), interval.evaluate(b));
            let walked = curve.walk_hull(from_t, to_t, self.budget, cx.stop, |points, by| {
                for q in points {
                    // each coordinate may be off by `by`, the place by sqrt(3) of that, and its height
                    // by sqrt(2) of that again: its shares along the axis and outward
                    let far = q.distance(end.at) + end.reach(*q);
                    let off = 2.5 * by + super::ROUNDING * far;
                    low = low.min(height(*q).map_or(f64::NEG_INFINITY, |h| h - off));
                }
                true
            });
            match walked {
                Ok(Some(_)) => {}
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Ok(None) | Err(_) => return Ok(Dip::Unsure),
            }
            if low >= least {
                continue;
            }
            read += 1;
            if read > DIPS {
                return Ok(Dip::Unsure);
            }
            todo.push([mid, b]);
            todo.push([a, mid]);
        }
        Ok(Dip::None)
    }

    /// Whether no opening parts the edge at `end`: it is closed in itself there, or a piece of it
    /// between the same two surfaces starts at that very vertex. A wall may still touch it there, as
    /// one tangent to a boss's foot does.
    fn goes_on_at_once(
        &mut self,
        end: &End<'_>,
        near: f64,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let body = self.body;
        if body.edge(end.edge).is_some_and(|e| {
            let [a, b] = e.ends();
            a == b
        }) {
            return Ok(true);
        }
        let on = |p: Point3| match end.on {
            Carrier::Circle(c, z, r) => on_circle(p, (c, z, r), near),
            Carrier::Line(d, _) => (p - end.at).cross(d).length() <= near,
            Carrier::Other => false,
        };
        for e in body
            .vertex(end.v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            if e.id() != end.edge && self.is_piece(end, e.id(), on, near, cx)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the edge goes on, not `picked`, across the very opening at `end`: the borders of the
    /// surface of `f`, followed on from the ceiling's border `e` that ends at `to`, come back to the
    /// edge's line past the end, or to its circle, where a piece of it between the same two surfaces
    /// starts. A foot in line with it elsewhere on the part is none.
    fn resumes(
        &mut self,
        end: &End<'_>,
        (f, e, to): (FaceId, EdgeId, VertexId),
        (picked, near): (&BTreeSet<EdgeId>, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let body = self.body;
        let on = |p: Point3| match end.on {
            Carrier::Circle(c, z, r) => on_circle(p, (c, z, r), near),
            Carrier::Line(d, _) => {
                let v = p - end.at;
                v.dot(d) > near && v.cross(d).length() <= near.max(FIND * v.length())
            }
            Carrier::Other => false,
        };
        let (mut v, mut from) = (to, e);
        let mut seen = BTreeSet::from([end.edge]);
        while seen.insert(from) {
            let Some(vertex) = body.vertex(v) else { break };
            let here = vertex.point();
            if on(here) {
                for e in vertex.edges().map(scx_brep::Edge::id) {
                    if !picked.contains(&e) && self.is_piece(end, e, on, near, cx)? {
                        return Ok(true);
                    }
                }
                break;
            }
            let by = (near, here.distance(end.at) + near);
            let Some((e, to, _)) = self.border_from(f, (v, from), by, cx)? else {
                break;
            };
            (v, from) = (to, e);
        }
        Ok(false)
    }

    /// How far from `at` along `run` the straight edge `e` begins: 0 where it passes there.
    fn short_of(
        &mut self,
        e: EdgeId,
        (at, run): (Point3, Vec3),
        cx: &Cx<'_>,
    ) -> Result<f64, InsertError> {
        self.pay(POINTS, cx)?;
        let ends = self.points(e).into_iter().take(2);
        let [lo, hi] = ends
            .map(|p| (p - at).dot(run))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
                [lo.min(h), hi.max(h)]
            });
        // (the sum makes one zero of the two: the order they are sorted in tells them apart)
        Ok(lo.max(-hi).max(0.0) + 0.0)
    }

    /// Whether of the borders `all` of the wall of `end` one that runs along `run` as `e` does begins
    /// nearer the picked edge, those with the edge's own faces left out.
    fn is_farther(
        &mut self,
        e: EdgeId,
        (end, run): (&End<'_>, Vec3),
        all: &[(EdgeId, FaceId)],
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let from = self.short_of(e, (end.at, run), cx)?;
        for &(x, g) in all {
            self.pay(POINTS, cx)?;
            let along = self
                .straight(x, near)
                .is_some_and(|d| d.cross(run).length() <= FIND);
            if x != e
                && along
                && !end.faces.contains(&g)
                && self.short_of(x, (end.at, run), cx)? + fine < from
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// How steeply the face `g` rises out of the face `f` into the opening at the middle `at` of the edge
    /// `e` between them, whatever surface it lies on: 1 straight up, below 0 down into the part, and 0
    /// also where that is not told.
    fn rises(
        &mut self,
        (e, at): (EdgeId, Point3),
        [g, f]: [FaceId; 2],
        cx: &Cx<'_>,
    ) -> Result<f64, InsertError> {
        let body = self.body;
        let (Some(n), Some(m)) = (self.out(f, at, cx)?, self.out(g, at, cx)?) else {
            return Ok(0.0);
        };
        let Some(edge) = body.edge(e) else {
            return Ok(0.0);
        };
        self.pay(1 + edge.fins().len() as u64, cx)?;
        let into = || {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let along = curve.tangent_dir(interval.evaluate(0.5), Approach::Above)?;
            let sense = edge.fins().find(|x| x.face == g)?.sense;
            into_face(body, g, m, (sense, along.into()))
        };
        Ok(into().map_or(0.0, |d| d.dot(n)))
    }

    /// What the filling of a convex edge's opening does about the face `g`, that bounds it as no other
    /// does: `past` the blend it stops before it, whatever it is; nearer it goes round what rises from
    /// `f`, and over what goes down from there where the blend does not reach it.
    fn amid(
        &mut self,
        (e, at): (EdgeId, Point3),
        [g, f]: [FaceId; 2],
        past: bool,
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<Amid, InsertError> {
        let rise = self.rises((e, at), [g, f], cx)?;
        let rises = rise > FIND;
        self.stands |= rises;
        self.blocked |= !rises && !self.lowered;
        if past || rises {
            return Ok(Amid::Stands);
        }
        if self.lowered {
            return Ok(Amid::Under);
        }
        if rise >= -FIND {
            return Ok(Amid::Unread);
        }
        // the blend goes less far in the deeper it is, so it reaches the pit first at its border on the
        // floor: a straight one at an end. One it touches, or nearly, counts as reached
        self.pay(2 * POINTS, cx)?;
        let clear = self.straight(e, near).is_some()
            && self.takes.is_some_and(|(from, wedge)| {
                let by = -2.0 * fine;
                !(self.points(e).iter()).any(|p| wedge.takes(*p - from, by, by))
            });
        self.pit |= !clear;
        Ok(if clear { Amid::Under } else { Amid::Unread })
    }

    /// Whether the blend of a straight convex edge between flat faces takes anything from under the floors
    /// of `chain`, seen from the edge at `end`: by the `wedge` it takes, or that
    /// holds what it takes. A flat floor lies under both faces, and is reached first at
    /// its border: it is asked at the points read there. A round one counts as reached.
    fn reaches_under(
        &mut self,
        chain: &[Floor],
        (end, wedge): (&End<'_>, Wedge),
        fine: f64,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for (f, _, q) in chain.iter().take(chain.len().saturating_sub(1)) {
            if !matches!(q, Quadric::Plane { .. }) {
                return Ok(true);
            }
            let border = self.border(*f, cx)?;
            if border.iter().any(|p| wedge.takes(*p - end.at, fine, 0.0)) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The floors of the `steps` that what stands out of them is told by: of one its own. A floor and the face
    /// that leads down from it, both reached, are one step: what is under both is the part's own, and where one
    /// of the two goes on past the other, as the top of a nose that stands out of the step does, what lies
    /// under it there is too. `None` of more, or of two that lie otherwise.
    fn one_step(&mut self, steps: &[Farther], fine: f64, cx: &Cx<'_>) -> Step<Vec<Level>> {
        let (one, two) = match steps {
            [(.., on)] => return Ok(Some(vec![*on])),
            [one, two] => (one, two),
            _ => return Ok(None),
        };
        if one.2.n.cross(two.2.n).length() <= FIND {
            return Ok(None);
        }
        let mut out = Vec::with_capacity(2);
        for ((.., level), (_, other, _)) in [(one, two), (two, one)] {
            let Some(other) = other.first() else {
                return Ok(None);
            };
            let border = self.border(other.0, cx)?;
            if !border.iter().any(|p| (*p - level.on).dot(level.n) > fine) {
                out.push(*level);
            }
        }
        Ok((!out.is_empty()).then_some(out))
    }

    /// The flat floor that the wall of `a` meets in its edge `e` along `run`, with the walk over it to the
    /// other wall, a point of it and its outward normal: where it goes from wall to wall, lies over every one
    /// of the borders `all` that begins nearer the picked edge, is reached by the `wedge` the blend takes,
    /// and goes on past the blend, whose section lies within `corners`. One that ends before that is a sill,
    /// and stands in the slot.
    #[allow(clippy::type_complexity)]
    fn step(
        &mut self,
        (a, b, way): (&End<'_>, &End<'_>, Way),
        (e, run, all): (EdgeId, Vec3, &[(EdgeId, FaceId)]),
        (wedge, corners, walls): (Wedge, &[Vec3], &[Flat; 2]),
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Step<(Vec<Floor>, Level)> {
        let Some(chain) = self.chain((a, b, way), (e, run, Bend::Convex), (near, fine), cx)? else {
            return Ok(None);
        };
        let [(f, _, Quadric::Plane { .. }), _] = chain[..] else {
            return Ok(None);
        };
        self.pay(POINTS, cx)?;
        let Some(&on) = self.points(e).first() else {
            return Ok(None);
        };
        let Some(n) = self.out(f, on, cx)? else {
            return Ok(None);
        };
        let from = self.short_of(e, (a.at, run), cx)?;
        for &(x, g) in all {
            self.pay(2 * POINTS, cx)?;
            let along = self
                .straight(x, near)
                .is_some_and(|d| d.cross(run).length() <= FIND);
            if x != e
                && along
                && !a.faces.contains(&g)
                && self.short_of(x, (a.at, run), cx)? + fine < from
                && !self.points(x).iter().all(|p| (*p - on).dot(n) < -fine)
            {
                return Ok(None);
            }
        }
        let Some(need) = extent(way, (a.at, run), corners, walls) else {
            return Ok(None);
        };
        let level = Level { on, n, run, need };
        let border = self.border(f, cx)?;
        let goes_on = border.iter().any(|p| level.is_past(*p, a.at, fine));
        if !self.is_reached((f, level), (a.at, wedge), fine, cx)? {
            return Ok(None);
        }
        if !goes_on {
            self.sill |= self.drops((f, e), (a.at, run), (from, fine), cx)?;
            return Ok(None);
        }
        Ok(Some((chain, level)))
    }

    /// Whether the floor `f`, met in `e` and beginning `from` the edge at `at` along `run`, ends farther on in
    /// a face that leads down from it: a sill.
    fn drops(
        &mut self,
        (f, e): (FaceId, EdgeId),
        (at, run): (Point3, Vec3),
        (from, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for (x, g) in self.across(f, cx)? {
            self.pay(2 * POINTS, cx)?;
            let on = self.points(x);
            let farther = |p: &Point3| (*p - at).dot(run).abs() > from + fine;
            let Some(&middle) = on.get(3) else { continue };
            if x != e && on.iter().all(farther) && self.rises((x, middle), [g, f], cx)? < -FIND {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the border of the flat face `f`, in the plane of `level`, comes by more than `fine` into what the
    /// `wedge` takes from the edge at `at`: by a bound of each of its edges, not by points of them. Of a round
    /// over a floor that leans along the edge the chord's side is asked, which holds all it takes.
    fn is_reached(
        &mut self,
        (f, level): (FaceId, Level),
        (at, wedge): (Point3, Wedge),
        fine: f64,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let [r0, r1] = wedge.rails;
        let along = r0.cross(r1);
        // from the edge toward the chord, and how far that is
        let chord = (r1 - r0).cross(along).normalized().map(|toward| {
            let far = Vec3::from(toward).dot(r0);
            if far < 0.0 {
                (-toward, -far)
            } else {
                (toward, far)
            }
        });
        let Some(chord) = chord else {
            return Ok(false);
        };
        let circle = || {
            // on the floor, square to the edge and away from it: where the round's circle comes up through it,
            // no farther than the chord does
            let toward = along.cross(level.n).normalized()?;
            let toward = if (r0 + r1).dot(toward.into()) < 0.0 {
                -toward
            } else {
                toward
            };
            let centre = (r0 + r1) * (r0.dot(r0) / (r0.dot(r0) + r0.dot(r1)));
            let high = (level.on - at - centre).dot(level.n);
            let half = (r0 - centre).length_squared() - high * high;
            let to_chord = Vec3::from(chord.0);
            let share = to_chord.dot(toward.into());
            let straight = along.dot(level.n).abs() <= FIND * along.length();
            (wedge.round && straight && half >= 0.0 && share > FIND).then(|| {
                let on_chord =
                    (chord.1 - (level.on - at).dot(level.n) * level.n.dot(to_chord)) / share;
                (
                    toward,
                    on_chord.min(centre.dot(toward.into()) - half.sqrt()),
                )
            })
        };
        let (toward, far) = circle().unwrap_or(chord);
        let body = self.body;
        let loops = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
        for u in loops.flat_map(Loop::uses) {
            self.pay(1, cx)?;
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(u.edge().id()).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            let read = curve.heights_over(*interval, at, toward, 0.25 * fine, self.budget, cx.stop);
            match read {
                // (one not read counts as reached)
                Ok(read) if read.as_ref().is_none_or(|h| h.least.hi < far - fine) => {
                    return Ok(true);
                }
                Ok(_) => {}
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(_) => return Ok(true),
            }
        }
        Ok(false)
    }

    /// Of the edges `on` of a floor, each with the face across it, the one from which the fewest faces
    /// lead to the wall `to`, each left in a straight edge along `run`; of several alike the one that
    /// begins nearest the point given. The faces `seen` are not crossed. `None` where none leads there.
    fn toward(
        &mut self,
        (on, mut seen): (Vec<(EdgeId, FaceId)>, BTreeSet<FaceId>),
        to: FaceId,
        (at, run): (Point3, Vec3),
        near: f64,
        cx: &Cx<'_>,
    ) -> Step<(EdgeId, FaceId)> {
        let mut begins = Vec::with_capacity(on.len());
        for x in on {
            begins.push((self.short_of(x.0, (at, run), cx)?, x));
        }
        begins.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the faces reached, each with the edge the floor is left by
        let mut next: VecDeque<((EdgeId, FaceId), FaceId)> =
            begins.into_iter().map(|(_, x)| (x, x.1)).collect();
        while let Some((first, g)) = next.pop_front() {
            if g == to {
                return Ok(Some(first));
            }
            if !seen.insert(g) {
                continue;
            }
            for (x, h) in self.across(g, cx)? {
                self.pay(POINTS, cx)?;
                let along = self.straight(x, near);
                if along.is_some_and(|d| d.cross(run).length() <= FIND) {
                    next.push_back((first, h));
                }
            }
        }
        Ok(None)
    }

    /// The faces from `a`'s wall over its edge `e` to `b`'s, each met in one straight edge along
    /// `run` in a corner of the opening's, with those edges; `None` where they do not lead there.
    /// Under a convex edge a face with more such edges, as something stands on it, is left by the one
    /// that leads there over the fewest faces ([`Self::toward`]).
    fn chain(
        &mut self,
        (a, b, way): (&End<'_>, &End<'_>, Way),
        (e, run, bend): (EdgeId, Vec3, Bend),
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Step<Vec<Floor>> {
        let mut out: Vec<Floor> = Vec::new();
        let (mut from, mut e) = (a.wall, e);
        while out.len() <= FLOORS {
            let next = faces_of(self.body, e).into_iter().find(|f| *f != from);
            let Some(next) = next.filter(|f| {
                *f != a.wall
                    && !a.faces.contains(f)
                    && !b.faces.contains(f)
                    && out.iter().all(|(g, ..)| g != f)
            }) else {
                return Ok(None);
            };
            let on = self.points(e);
            let (Some(&on), Some(q)) = (on.first(), self.form(next, near, cx)?) else {
                return Ok(None);
            };
            // back up on the edge's own line: a piece of it stands between the walls
            if self
                .border(next, cx)?
                .iter()
                .any(|p| way.over(a.at, b.at, *p, fine))
            {
                return Ok(None);
            }
            let Some(n) = self.out(next, on, cx)? else {
                return Ok(None);
            };
            let along = match q {
                Quadric::Plane { .. } => n.dot(run).abs() <= FIND,
                // round about the run, hollow or bulging
                Quadric::Cone { axis, tan, .. } => tan == 0.0 && axis.cross(run).length() <= FIND,
            };
            // the first floor and the last wall stand before the faces they are met from
            let ends = out.is_empty() || next == b.wall;
            let corner = !ends || !matches!(q, Quadric::Plane { .. }) || {
                let [_, before] = out_of(&q, (on, n), &self.border(from, cx)?);
                before > fine
            };
            if !along || !corner {
                return Ok(None);
            }
            out.push((next, e, q));
            if next == b.wall {
                return Ok(Some(out));
            }
            let mut on: Vec<(EdgeId, FaceId)> = self
                .across(next, cx)?
                .into_iter()
                .filter(|(x, _)| {
                    *x != e
                        && self
                            .straight(*x, near)
                            .is_some_and(|d| d.cross(run).length() <= FIND)
                })
                .collect();
            if on.len() > 1 && bend == Bend::Convex {
                let past: BTreeSet<FaceId> = (out.iter().map(|c| c.0))
                    .chain([a.wall])
                    .chain(a.faces)
                    .chain(b.faces)
                    .collect();
                let first = self.toward((on, past), b.wall, (a.at, run), near, cx)?;
                on = first.into_iter().collect();
            }
            let [(on, _)] = on[..] else { return Ok(None) };
            (from, e) = (next, on);
        }
        Ok(None)
    }

    /// The prism the `chain` of floors makes with the walls, where the blend whose section lies
    /// within `corners` reaches past it.
    #[expect(
        clippy::too_many_lines,
        reason = "one prism: the walls' lines, the floors' outline and the lid, each from the one before"
    )]
    fn prism(
        &mut self,
        (a, way, corners): (&End<'_>, Way, &[Vec3]),
        (walls, faces, bend): (&[Flat; 2], &[Sided], Bend),
        (run, chain): (Vec3, &[Floor]),
        (reach, near, fine): (f64, f64, f64),
        cx: &Cx<'_>,
    ) -> Step<Slot> {
        let o = a.at;
        // across the slot, and out of it: away from the first floor's edge along the wall. Round a
        // circle from one end to the other, as the way on at one of them leans to the opening
        let over = match way {
            Way::Line(_) => a.onward,
            Way::Turn { .. } => walls[1].1 - o,
        };
        let Some(u) = (over - run * over.dot(run)).normalized() else {
            return Ok(None);
        };
        let u = Vec3::from(u);
        let foot = chain
            .first()
            .and_then(|c| self.points(c.1).first().copied());
        let Some(foot) = foot else { return Ok(None) };
        let border = self.border(a.wall, cx)?;
        let up = run.cross(u);
        // a convex edge lies above the floor; the wall may go on farther down where the slot gets deeper
        let rise: f64 = if bend == Bend::Convex {
            (o - foot).dot(up)
        } else {
            border.iter().map(|p| (*p - foot).dot(up)).sum()
        };
        let run = if rise < 0.0 { -run } else { run };
        let up = run.cross(u);
        let flat = |p: Point3| Point2::new((p - o).dot(u), (p - o).dot(up));
        let height = |p: Point3| (p - o).dot(run);
        // the walls' lines, upward
        let line = |n: Vec3| -> Option<Vec3> {
            let d = Vec3::from(run.cross(n).normalized()?);
            let d = if d.dot(up) < 0.0 { -d } else { d };
            (d.dot(up) > FIND).then_some(d)
        };
        let (Some(rise_a), Some(rise_b)) = (line(walls[0].0), line(walls[1].0)) else {
            return Ok(None);
        };
        // the floors' outline: where two flat faces meet, their planes' own line
        let mut feet: Vec<Point2> = Vec::with_capacity(chain.len());
        let mut before = Quadric::Plane {
            origin: walls[0].1,
            normal: walls[0].0,
        };
        for (_, e, q) in chain {
            let Some(&on) = self.points(*e).first() else {
                return Ok(None);
            };
            let met = match (before, *q) {
                (
                    Quadric::Plane {
                        origin: p,
                        normal: n,
                    },
                    Quadric::Plane {
                        origin: q,
                        normal: m,
                    },
                ) => meet(
                    (flat(p), n.dot(u), n.dot(up)),
                    (flat(q), m.dot(u), m.dot(up)),
                ),
                _ => None,
            };
            let on = flat(on);
            feet.push(met.filter(|p| (*p - on).length() <= near).unwrap_or(on));
            before = *q;
        }
        let (Some(&first), Some(&last)) = (feet.first(), feet.last()) else {
            return Ok(None);
        };
        // a round floor that bulges into the slot is highest between its feet
        let mut bulges = vec![false; chain.len()];
        let mut highest = feet.clone();
        // the flat floors, each by its two feet: round a circle a blend may pass below one of them
        // and below none of its feet
        let mut flats: Vec<[Point2; 2]> = Vec::new();
        // the round ones about the circle's own direction, each by its middle, whether it bulges, and
        // its two feet: a line of the blend is deepest in one on the line through both middles
        let mut rounds: Vec<(Point2, bool, [Point2; 2])> = Vec::new();
        for (((f, e, q), bulge), ends) in chain.iter().zip(&mut bulges).zip(feet.windows(2)) {
            let [from, to] = ends else { continue };
            let Quadric::Cone { origin, .. } = q else {
                if matches!(way, Way::Turn { .. }) {
                    flats.push([*from, *to]);
                }
                continue;
            };
            let Some(&on) = self.points(*e).first() else {
                return Ok(None);
            };
            let Some(n) = self.out(*f, on, cx)? else {
                return Ok(None);
            };
            let c = flat(*origin);
            *bulge = n.dot(on - *origin) > 0.0;
            if *bulge && (from.x - c.x) * (to.x - c.x) < 0.0 {
                highest.push(Point2::new(c.x, c.y + (*from - c).length()));
            }
            if matches!(way, Way::Turn { axis, .. } if axis.cross(run).length() <= FIND) {
                rounds.push((c, *bulge, [*from, *to]));
            }
        }
        // every line of the blend from wall to wall: the heights along the run it lies at, how
        // high out of the slot, and whether it passes below one of the feet
        let (mut need, mut top, mut below) = ([f64::INFINITY, f64::NEG_INFINITY], 0.0_f64, false);
        for c in corners {
            let p = o + *c;
            let (Some(t0), Some(t1)) = (
                way.meets(p, walls[0].0, walls[0].1),
                way.meets(p, walls[1].0, walls[1].1),
            ) else {
                return Ok(None);
            };
            let [lo, hi] = way.heights(p, [t0, t1], (o, run));
            need = [need[0].min(lo), need[1].max(hi)];
            top = top.max(way.heights(p, [t0, t1], (o, up))[1]);
            for [from, to] in &flats {
                let at = |f: &Point2| o + u * f.x + up * f.y;
                let across = at(to) - at(from);
                let Some(n) = run.cross(across).normalized().map(Vec3::from) else {
                    continue;
                };
                let n = if n.dot(up) < 0.0 { -n } else { n };
                let (Some(s0), Some(s1)) = (way.nearest(p, u, at(from)), way.nearest(p, u, at(to)))
                else {
                    return Ok(None);
                };
                below |= way.heights(p, [s0, s1], (at(from), n))[0] < -fine;
            }
            for (c, bulge, [from, to]) in &rounds {
                let Way::Turn { centre, axis, .. } = way else {
                    continue;
                };
                let (arm, x, y) = Way::arms(p, centre, axis);
                let (middle, r) = (flat(arm), (*from - *c).length());
                // the way from `p` goes on between the walls only, not to the circle's far side
                let half = 0.5 * (t0 + t1);
                let between = |at: Point2| {
                    let v = o + u * at.x + up * at.y - arm;
                    let t = half + wrapped(fmath::atan2(v.dot(y), v.dot(x)) - half);
                    t > t0.min(t1) && t < t0.max(t1)
                };
                let far = (flat(p) - middle).length();
                let Some(d) = (*c - middle).normalized().map(Vec2::from) else {
                    continue;
                };
                for at in [middle + d * far, middle - d * far] {
                    let off = at - *c;
                    let on = *c + off * (r / off.length());
                    let over = (on.x - from.x) * (on.x - to.x) < 0.0 && (on.y > c.y) == *bulge;
                    let deep = if *bulge {
                        r - off.length()
                    } else {
                        off.length() - r
                    };
                    below |= over && deep > fine && between(at);
                }
            }
            for f in &highest {
                // round a circle a line of the blend may turn back before it is over the foot
                let Some(t) = way.meets(p, u, o + u * f.x) else {
                    continue;
                };
                below |= flat(way.point(p, t)).y < f.y - fine;
            }
        }
        let below_own = below;
        // round a circle the opening's borders were followed already: the blend goes over it wherever
        // between the walls that is
        below |= self.over && matches!(way, Way::Turn { .. });
        self.under |= below;
        // the opening's faces against the edge's two: under both of a convex edge, whose material
        // it is cut from; at a concave edge, under or crossing into at least one of them (a window
        // at a foot may cut into both wall and floor)
        let mut all = border;
        for (f, ..) in chain {
            all.extend(self.border(*f, cx)?);
        }
        let (mut low, mut high) = (Stop::default(), Stop::default());
        let mut behind: Vec<(FaceId, Point3)> = Vec::new();
        let mut behind_planes: Vec<(Point3, Vec3)> = Vec::new();
        let mut mouth_lids: Vec<(FaceId, Point3)> = Vec::new();
        let mut lid: Option<(Point3, Vec3)> = None;
        let mut under = 0;
        let mut straddles = 0;
        // an opening low over the face is on it, not under it
        let wholly_under = |[lo, hi]: [f64; 2]| hi <= near && hi <= fine.max(-lo);
        let mut exit_sides: Vec<Sided> = Vec::new();
        let mut exits: BTreeSet<FaceId> = BTreeSet::new();
        for (&f, &(q, n)) in a.faces.iter().zip(faces) {
            let [lo, hi] = out_of(&q, (o, n), &all);
            if wholly_under([lo, hi]) {
                under += 1;
                if n.dot(run).abs() > FIND
                    && (bend == Bend::Concave || n.dot(run).abs() >= n.dot(up).abs())
                {
                    exit_sides.push((q, n));
                    exits.insert(f);
                }
                continue;
            }
            if bend == Bend::Concave && lo < -fine {
                straddles += 1;
                continue;
            }
            let Quadric::Plane { .. } = q else {
                return Ok(None);
            };
            if lo < -fine {
                return Ok(None);
            }
            if n.cross(run).length() <= FIND {
                let end = if n.dot(run) < 0.0 {
                    &mut high
                } else {
                    &mut low
                };
                end.closed.push(0.0);
            } else if n.dot(run).abs() <= FIND && lid.is_none() {
                lid = Some((o, n));
            } else {
                return Ok(None);
            }
        }
        let fits_faces = if bend == Bend::Convex {
            under == 2
        } else {
            under + straddles >= 1
        };
        if !fits_faces {
            return Ok(None);
        }
        // where it ends along the run
        let mut own: BTreeSet<EdgeId> = chain.iter().map(|c| c.1).collect();
        // whether something stands no farther in than the blend goes; and the faces told so, or past the
        // blend, whichever wall or floor they are met from
        let (mut within, mut met) = (false, BTreeSet::new());
        let size = a.at.distance(walls[1].1) + reach;
        let past = 0.5 * reach;
        for f in core::iter::once(a.wall).chain(chain.iter().map(|c| c.0)) {
            for (e, g) in self.across(f, cx)? {
                // (a wall's foot is in pieces where something stands against it)
                let of_chain =
                    bend == Bend::Convex && (g == a.wall || chain.iter().any(|c| c.0 == g));
                if of_chain || !own.insert(e) {
                    continue;
                }
                let q = self.form(g, near, cx)?;
                if q.is_none() && bend == Bend::Concave {
                    return Ok(None);
                }
                // the edge's own face goes on there: a stop a little under it, however little against
                // the gap, is the opening's
                let on = self.points(e);
                let goes_on = |(s, n): &Sided| {
                    let [lo, hi] = out_of(s, (o, *n), &on);
                    q.is_some_and(|q| s.same(&q, near, size)) && lo >= -fine && hi <= fine
                };
                if faces.iter().any(goes_on) {
                    if exit_sides.iter().any(goes_on) {
                        exits.insert(g);
                    }
                    continue;
                }
                let Some(&middle) = on.get(3) else {
                    return Ok(None);
                };
                let beside = |h: f64| {
                    if h > need[1] + past + near {
                        1
                    } else if h < need[0] - past - near {
                        -1
                    } else {
                        0
                    }
                };
                let at: Vec<i32> = on.iter().map(|p| beside(height(*p))).collect();
                if q.is_some() && at.iter().all(|x| *x == 1) {
                    high.past.push((g, middle));
                    continue;
                }
                if q.is_some() && at.iter().all(|x| *x == -1) {
                    low.past.push((g, middle));
                    continue;
                }
                // how far past the blend the edge begins, and on which side
                let [least, most] = on
                    .iter()
                    .map(|p| height(*p))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
                        [lo.min(h), hi.max(h)]
                    });
                let (above, below_it) = (least - need[1], need[0] - most);
                let by = above.max(below_it);
                let Some(q) = q else {
                    if !met.contains(&g) {
                        match self.amid(
                            (e, middle),
                            [g, f],
                            Stop::fits(by, fine),
                            (near, fine),
                            cx,
                        )? {
                            Amid::Stands => met.insert(g),
                            Amid::Under => continue,
                            Amid::Unread => return Ok(None),
                        };
                    }
                    within |= !Stop::before([&mut low, &mut high], [below_it, above], fine);
                    continue;
                };
                let Some(n) = self.out(g, middle, cx)? else {
                    return Ok(None);
                };
                // each thing that stands there brings its feet to `all`, and its faces are read against it
                if self.blocked || self.stands {
                    self.pay(all.len() as u64, cx)?;
                }
                let [lo, hi] = out_of(&q, (middle, n), &all);
                if hi <= fine && n.dot(run).abs() > FIND {
                    let end = if n.dot(run) > 0.0 {
                        &mut high
                    } else {
                        &mut low
                    };
                    end.out.push((g, middle));
                } else if hi <= fine && n.dot(up) > FIND {
                    // the opening comes out through a face at the mouth of the section
                    mouth_lids.push((g, middle));
                } else if lo >= -fine && matches!(q, Quadric::Plane { .. }) {
                    // one that leans by what is seen over the opening bounds the filling as it is
                    if n.cross(run).length() > FIND || n.cross(run).length() * size > fine {
                        for c in corners {
                            let p = o + *c;
                            for (m, w) in walls {
                                let Some(t) = way.meets(p, *m, *w) else {
                                    return Ok(None);
                                };
                                below |= (way.point(p, t) - middle).dot(n) < -fine;
                            }
                        }
                        let closes_mouth =
                            lid.is_none() && n.dot(run).abs() <= FIND && n.dot(up) < -FIND && {
                                let on = (flat(middle), n.dot(u), n.dot(up));
                                let wall =
                                    |(wn, wp): Flat| meet((flat(wp), wn.dot(u), wn.dot(up)), on);
                                matches!(
                                    (wall(walls[1]), wall(walls[0])),
                                    (Some(p), Some(q))
                                        if p.y > last.y + fine && q.y > first.y + fine
                                )
                            };
                        if closes_mouth {
                            lid = Some((middle, n));
                        } else {
                            behind.push((g, middle));
                            behind_planes.push((middle, n));
                        }
                        continue;
                    }
                    let end = if n.dot(run) < 0.0 {
                        &mut high
                    } else {
                        &mut low
                    };
                    end.closed.push(height(middle));
                } else if bend == Bend::Concave {
                    return Ok(None);
                } else {
                    // the opening goes on on both sides of it, or round it
                    if !met.contains(&g) {
                        match self.amid(
                            (e, middle),
                            [g, f],
                            Stop::fits(by, fine),
                            (near, fine),
                            cx,
                        )? {
                            Amid::Stands => met.insert(g),
                            Amid::Under => continue,
                            Amid::Unread => return Ok(None),
                        };
                    }
                    within |= !Stop::before([&mut low, &mut high], [below_it, above], fine);
                }
            }
        }
        let margin = MARGIN * corners.iter().map(|c| c.length()).fold(reach, f64::max);
        // how far the column goes on to the side `d` from `end`: in a hollow face of the edge's no
        // farther than its axis, as the blend over a wide opening may reach round to the far side
        let on_from = |d: Vec3, end: f64| -> f64 {
            faces.iter().fold(margin, |on, (q, n)| match *q {
                Quadric::Cone { origin, axis, .. } if n.dot(d) > FIND => {
                    let v = origin - o;
                    let v = v - axis * v.dot(axis);
                    if v.dot(*n) > 0.0 {
                        on.min((v.dot(d) - end).max(0.0))
                    } else {
                        on
                    }
                }
                _ => on,
            })
        };
        let mut levels = [0.0; 2];
        let mut cut_levels = [None; 2];
        let mut lids: Vec<(FaceId, Point3)> = mouth_lids;
        let mut caps: Vec<f64> = Vec::new();
        let ends = [(-1.0, low), (1.0, high)];
        for ((k, (end, need)), (way, stop)) in levels.iter_mut().zip(need).enumerate().zip(&ends) {
            let farthest = all
                .iter()
                .map(|p| height(*p) * way)
                .fold(need * way, f64::max);
            // short of what stands past the blend, unless the opening is closed before
            let clear = stop
                .stands
                .filter(|by| !within && stop.closed.iter().all(|h| (h - need) * way > *by));
            *end = if let Some(by) = clear {
                let level = need + past.min(0.5 * by) * way;
                caps.push(level);
                lids.extend(stop.out.iter().copied());
                level
            } else if let Some(&level) = stop.closed.first() {
                if !stop.out.is_empty() || stop.closed.iter().any(|h| (h - level).abs() > fine) {
                    return Ok(None);
                }
                below |= (need - level) * way > fine;
                level
            } else if stop.out.is_empty() && !stop.past.is_empty() {
                let level = need + past * way;
                caps.push(level);
                level
            } else {
                lids.extend(stop.out.iter().chain(&stop.past).copied());
                exits.extend(stop.out.iter().chain(&stop.past).map(|&(g, _)| g));
                if let Some(slot) = cut_levels.get_mut(k) {
                    *slot = Some(farthest * way);
                }
                (farthest + on_from(run * *way, farthest)) * way
            };
        }
        if !below || levels[1] - levels[0] <= fine {
            return Ok(None);
        }
        // the section, closed by the face the opening stands on, or open past the edge's faces
        let reaches = |from: Point2, d: Vec3, y: f64| {
            let d = [d.dot(u), d.dot(up)];
            Point2::new(from.x + d[0] * (y - from.y) / d[1], y)
        };
        let mouth = all.iter().map(|p| flat(*p).y).fold(top, f64::max);
        let tops = if let Some((at, n)) = lid {
            let on = (flat(at), n.dot(u), n.dot(up));
            let wall = |(n, p): Flat| meet((flat(p), n.dot(u), n.dot(up)), on);
            let (Some(p), Some(q)) = (wall(walls[1]), wall(walls[0])) else {
                return Ok(None);
            };
            [p, q]
        } else {
            // short of where walls that lean over the slot would meet
            let on = on_from(up, mouth);
            let y = mouth + on;
            let wide = |y: f64| reaches(last, rise_b, y).x - reaches(first, rise_a, y).x;
            let (w0, w1) = (wide(mouth), wide(y));
            if w0 <= fine {
                return Ok(None);
            }
            let y = if w1 < 0.5 * w0 {
                mouth + on * 0.5 * w0 / (w0 - w1)
            } else {
                y
            };
            [reaches(last, rise_b, y), reaches(first, rise_a, y)]
        };
        let mut outline = feet.clone();
        if self.lowered {
            // down past the blend: what of the part lies there, under the floor too, is filled round
            let low = corners
                .iter()
                .map(|c| flat(o + *c).y)
                .fold(first.y.min(last.y), f64::min)
                - past;
            let (left, right) = (reaches(first, rise_a, low), reaches(last, rise_b, low));
            if right.x - left.x <= fine {
                return Ok(None);
            }
            outline = vec![left, right];
        }
        outline.extend(tops);
        let area: f64 = outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .map(|(p, q)| p.x * q.y - p.y * q.x)
            .sum();
        let mut section: Vec<Segment> = Vec::with_capacity(outline.len());
        for (i, (p, q)) in outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .enumerate()
        {
            section.push(match chain.get(i) {
                Some((_, _, Quadric::Cone { origin, .. })) if i + 1 < chain.len() => {
                    let sense = if (area > 0.0) == bulges.get(i).is_some_and(|b| *b) {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    };
                    Segment::arc(flat(*origin), *p, *q, sense)
                }
                _ => Segment::line(*p, *q),
            });
        }
        let (Ok(section), Some(frame)) = (
            Region::new(section, Vec::new(), cx.doc.resolution()),
            Frame::new(o, run, u),
        ) else {
            return Ok(None);
        };
        // a point of the opening past the end; beside a foot, off the face it stands on
        let middle = match way {
            Way::Line(d) => a.at + d * (0.5 * a.at.distance(walls[1].1)).min(0.25 * reach),
            Way::Turn { gap, .. } => way.point(a.at, 0.5 * gap),
        };
        let deep = highest
            .iter()
            .map(|f| f.y)
            .fold(f64::NEG_INFINITY, f64::max);
        let beyond = if bend == Bend::Convex {
            middle
        } else {
            let normal_at = |(q, n): &Sided| -> Vec3 {
                match *q {
                    Quadric::Plane { .. } => *n,
                    Quadric::Cone { origin, axis, .. } => {
                        let off = |p: Point3| {
                            let v = p - origin;
                            v - axis * v.dot(axis)
                        };
                        // the normal at the edge, turned about the axis with the point
                        match (off(o).normalized(), off(middle).normalized()) {
                            (Some(a), Some(b)) => {
                                Vec3::from(b) * n.dot(a.into()) + axis * n.dot(axis)
                            }
                            _ => *n,
                        }
                    }
                }
            };
            // a far side that goes round with the edge is higher at its feet than the middle is
            let mut clear = flat(middle).y - deep;
            if clear <= fine {
                clear = f64::INFINITY;
                for (_, e, q) in chain {
                    let Some(&on) = self.points(*e).first() else {
                        return Ok(None);
                    };
                    let n = match q {
                        Quadric::Plane { normal, .. } => *normal,
                        Quadric::Cone { .. } => up,
                    };
                    let [d, _] = out_of(q, (on, n), &[middle]);
                    if d.abs() > fine {
                        clear = clear.min(d.abs());
                    }
                }
            }
            let mut by = clear.min(levels[1] - levels[0]).min(reach);
            if let Some((at, n)) = lid {
                let d = (middle - at).dot(n);
                if d > fine {
                    by = by.min(d);
                }
            }
            for &(at, n) in &behind_planes {
                let d = (middle - at).dot(n);
                if d > fine {
                    by = by.min(d);
                }
            }
            let h_mid = height(middle);
            for end_gap in [h_mid - levels[0], levels[1] - h_mid] {
                if end_gap > fine {
                    by = by.min(end_gap);
                }
            }
            let mut off = Vec3::ZERO;
            for side in faces {
                let [lo, hi] = out_of(&side.0, (o, side.1), &all);
                let nm = normal_at(side);
                if lo < -fine {
                    by = by.min(-lo);
                    off -= nm;
                } else {
                    if hi > fine {
                        by = by.min(hi);
                    }
                    off += nm;
                }
            }
            let scale = off.length().max(1.0);
            middle + off * (0.25 * by / scale)
        };
        Ok(Some(Slot {
            edge: a.edge,
            wall: a.wall,
            v: a.v,
            at: a.at,
            chain: core::iter::once(a.wall)
                .chain(chain.iter().map(|c| c.0))
                .collect(),
            sides: a.faces,
            bend,
            frame,
            section,
            levels,
            cut_levels,
            exits,
            lids,
            behind,
            caps,
            beyond,
            reach,
            fine,
            over: false,
            round: false,
            own: below_own,
            takes: Takes::Untold,
            step: Vec::new(),
            other: None,
        }))
    }
}

/// Where two lines of a plane meet, each a point and its normal's parts; `None` where they run
/// nearly the same way.
fn meet((p, a, b): (Point2, f64, f64), (q, c, d): (Point2, f64, f64)) -> Option<Point2> {
    let det = a * d - b * c;
    let (s, t) = (a * p.x + b * p.y, c * q.x + d * q.y);
    (det.abs() > FIND).then(|| Point2::new((s * d - b * t) / det, (a * t - s * c) / det))
}

/// How far along `run` from `o` the lines of a blend whose section has the `corners` lie between the two
/// `walls`; `None` where one does not meet both.
fn extent(
    way: Way,
    (o, run): (Point3, Vec3),
    corners: &[Vec3],
    walls: &[Flat; 2],
) -> Option<[f64; 2]> {
    let [(n0, w0), (n1, w1)] = *walls;
    let mut need = [f64::INFINITY, f64::NEG_INFINITY];
    for c in corners {
        let p = o + *c;
        let ends = [way.meets(p, n0, w0)?, way.meets(p, n1, w1)?];
        let [lo, hi] = way.heights(p, ends, (o, run));
        need = [need[0].min(lo), need[1].max(hi)];
    }
    Some(need)
}

impl Slot {
    /// Whether the opening was read along a floor that begins farther in, which the blend takes its share of.
    pub(super) fn has_step(&self) -> bool {
        !self.step.is_empty()
    }

    /// Of what is `stood` in the filling, the bodies that the blend may take nothing of. Where a floor begins
    /// farther in, what hangs together with it is the part's own up to its level, and only what rises over
    /// that stands there. What is apart from it, as a post before it, stands there whole.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn posts(&self, stood: Brep, meter: &mut Meter, cx: &mut Cx<'_>) -> Step<Vec<Brep>> {
        if self.step.is_empty() {
            return Ok(Some(vec![stood]));
        }
        // perf: #4685: where a floor begins farther in, a pass over what of the part is in the filling, and a
        // copy of each piece of it; where something rises over that floor, a prism and a Boolean
        let size = (stood.face_slots() + stood.edge_slots() + stood.vertex_slots()) as u64;
        meter.pay(size, cx)?;
        let lumps: Vec<RegionId> = stood.lumps().collect();
        let mut parent: Vec<usize> = (0..lumps.len()).collect();
        if lumps.len() > 1 {
            meter.pay(size, cx)?;
            for c in stood.region_contacts() {
                meter.pay(lumps.len() as u64, cx)?;
                let at = c.regions.map(|r| lumps.iter().position(|l| *l == r));
                if let [Some(i), Some(j)] = at {
                    union_find::join(&mut parent, i, j);
                }
            }
        }
        // the floor's own faces there, past the blend
        let mut floors: Vec<FaceId> = Vec::new();
        for f in stood.faces() {
            meter.pay(1, cx)?;
            let Some(Quadric::Plane { origin, normal }) = Quadric::of(&stood, f.id()) else {
                continue;
            };
            let on: Vec<&Level> = (self.step.iter())
                .filter(|l| {
                    normal.cross(l.n).length() <= FIND
                        && (l.on - origin).dot(l.n).abs() <= self.fine
                })
                .collect();
            if on.is_empty() {
                continue;
            }
            for u in f.loops().flat_map(Loop::uses) {
                meter.pay(1, cx)?;
                let past = u.edge().ends().into_iter().any(|v| {
                    stood.vertex(v).is_some_and(|v| {
                        on.iter().any(|l| l.is_past(v.point(), self.at, self.fine))
                    })
                });
                if past {
                    floors.push(f.id());
                    break;
                }
            }
        }
        let mut out = Vec::new();
        for group in union_find::groups(&mut parent, lumps.iter().copied().enumerate()) {
            let piece = if group.len() == lumps.len() {
                stood.clone()
            } else {
                meter.pay(size, cx)?;
                match stood.part(&group, cx.doc) {
                    Ok((piece, _)) => piece,
                    Err(_) => return Ok(None),
                }
            };
            let of: BTreeSet<RegionId> = group.into_iter().collect();
            if !floors.iter().any(|f| super::in_lumps(&stood, *f, &of)) {
                out.push(piece);
                continue;
            }
            for at in &self.step {
                let Some(over) = self.over_the_step(&piece, *at, meter, cx)? else {
                    return Ok(None);
                };
                out.extend(over);
            }
        }
        Ok(Some(out))
    }

    /// What of `piece` rises over the floor's plane: none where that is not seen.
    fn over_the_step(
        &self,
        piece: &Brep,
        Level { on, n, run, .. }: Level,
        meter: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Step<Option<Brep>> {
        let Some(frame) = Frame::new(on, n, run) else {
            return Ok(None);
        };
        let Some((moved, _)) = super::in_frame(piece, &frame, meter, cx)? else {
            return Ok(None);
        };
        let (mut rises, mut far) = (false, self.reach);
        for f in moved.faces() {
            meter.pay(1, cx)?;
            let Some(held) = meter.tight_box(&moved, f.id(), cx)? else {
                return Ok(None);
            };
            // (a face's box is wider than the face by the resolution itself)
            rises |= held.max().z > 2.0 * self.fine;
            for p in [held.min(), held.max()] {
                far = far.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
            }
        }
        if !rises {
            return Ok(Some(None));
        }
        let far = 2.0 * far;
        let corners = [[-far, -far], [far, -far], [far, far], [-far, far]];
        let corners = corners.map(|[x, y]| Point2::new(x, y));
        let next = corners.iter().cycle().skip(1);
        let outline = corners
            .iter()
            .zip(next)
            .map(|(p, q)| Segment::line(*p, *q))
            .collect();
        let Some(under) = meter.prism(&frame, outline, Vec::new(), [-far, 0.0], cx)? else {
            return Ok(None);
        };
        let over = meter.op(piece, &under, scx_boolean::BooleanOp::Subtract, cx)?;
        Ok(over.map(|o| Some(o.body).filter(|b| b.faces().len() > 0)))
    }

    /// Whether `stood`, that stands in the filling, is in the blend's way. Between flat faces a chamfer or
    /// a round is seen to take something of it at a corner of it or at one of the points read of its edges,
    /// each edge paid for first; and of another section it is not shown to be clear ([`Self::is_clear`]).
    /// Between others a Boolean tells whether what the blend takes meets it. What is not told is in the way.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn cuts(
        &self,
        stood: &Brep,
        meter: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let clear = match &self.takes {
            Takes::Section(wedge) => {
                for e in stood.edges() {
                    meter.pay(POINTS, cx)?;
                    let mut points = points_of(stood, e.id()).into_iter();
                    if points.any(|p| wedge.takes(p - self.at, self.fine, self.fine)) {
                        return Ok(true);
                    }
                }
                return Ok(false);
            }
            Takes::Within(rails) => self.is_clear(stood, *rails, meter, cx),
            Takes::Swept(swept) => self.is_apart(stood, swept, meter, cx),
            Takes::Untold => return Ok(true),
        };
        match clear {
            // a step that fails here tells nothing of the post
            Err(InsertError::OverOpening { .. }) => Ok(true),
            clear => Ok(!clear?),
        }
    }

    /// Whether `stood` and what the blend takes have nothing in common, by a Boolean.
    fn is_apart(
        &self,
        stood: &Brep,
        swept: &Swept,
        meter: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(held) = stood.bounding_box() else {
            return Ok(false);
        };
        let far = held
            .min()
            .distance(self.at)
            .max(held.max().distance(self.at))
            + held.min().distance(held.max());
        // perf: #3597: per slot in which something stands between faces that are not both flat, a solid
        // and a Boolean
        let Some(taken) = swept.solid(self.at, far, meter, cx)? else {
            return Ok(false);
        };
        let met = meter.op(stood, &taken, scx_boolean::BooleanOp::Intersect, cx)?;
        Ok(met.is_some_and(|m| m.body.faces().len() == 0))
    }

    /// Whether the whole of `stood` is shown to lie past the chord between the `rails`, or before it by no
    /// more than is seen of a distance: by a bound of all its faces, not by points of them. `false` where
    /// there is none.
    fn is_clear(
        &self,
        stood: &Brep,
        [r0, r1]: [Vec3; 2],
        meter: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        // the chord's plane, its normal away from the edge
        let along = r0.cross(r1);
        let chord = r1 - r0;
        let out = chord.cross(along);
        let out = if out.dot(r0) < 0.0 { -out } else { out };
        let Some(on) = Frame::new(self.at + r0, out, along) else {
            return Ok(false);
        };
        let Some((moved, _)) = super::in_frame(stood, &on, meter, cx)? else {
            return Ok(false);
        };
        for f in moved.faces() {
            meter.pay(1, cx)?;
            // (a face's box is wider than the face by the resolution itself)
            let held = meter.tight_box(&moved, f.id(), cx)?;
            if held.is_none_or(|b| b.min().z < -2.0 * self.fine) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The next reading of the opening.
    pub(super) fn other(&self) -> Option<&Self> {
        self.other.as_deref()
    }

    /// The plan that fills it; `None` where a face about it is not read.
    pub(super) fn plan(&self, body: &Brep) -> Option<PastOpening> {
        let (o, run) = (self.frame.origin(), Vec3::from(self.frame.z()));
        let (x, y) = (Vec3::from(self.frame.x()), Vec3::from(self.frame.y()));
        let mut corners = Vec::new();
        for s in self.section.outer().segments() {
            // an arc's middle reaches past its ends by no more than its radius
            for p in [s.point_at(0.0), s.point_at(0.5)] {
                corners.extend(self.levels.map(|h| o + x * p.x + y * p.y + run * h));
            }
        }
        let first = corners.first()?;
        let wide = corners
            .iter()
            .map(|c| c.distance(*first))
            .fold(0.0, f64::max);
        let reach = 2.0 * wide + MARGIN * self.reach;
        let [s0, s1] = self.sides;
        let of = |f: FaceId, p: Point3| super::support(body, f, p, &corners, reach);
        Some(PastOpening {
            frame: self.frame,
            profile: self.section.clone(),
            levels: self.levels,
            cut_levels: self.cut_levels,
            exits: self.exits.clone(),
            stands: self
                .behind
                .iter()
                .map(|(f, p)| Some(of(*f, *p)?.turned_over()))
                .collect::<Option<Vec<_>>>()?,
            supports: [of(s0, self.at)?, of(s1, self.at)?],
            lids: self
                .lids
                .iter()
                .map(|(f, p)| of(*f, *p))
                .collect::<Option<Vec<_>>>()?,
            either: Vec::new(),
            beyond: self.beyond,
            tolerance: self.fine,
            walls: self.chain.clone(),
            both: self.bend == Bend::Convex,
            caps: self.caps.iter().map(|h| (o + run * *h, run)).collect(),
            rest: Vec::new(),
            gives: Vec::new(),
        })
    }

    /// The slot's walls and floors.
    pub(super) fn faces(&self) -> &[FaceId] {
        &self.chain
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::units::Length;

    use super::super::edge_middle;
    use super::super::lone_piece::lone_ends;
    use super::super::tests::{fail_after, in_cx, steps};
    use super::*;
    use crate::Chamfer;

    /// No end asked for a style.
    const UNASKED: Styles<'static> = Styles {
        stops_at: &|_, _| false,
        built_on: &|_, _| false,
    };

    /// Of three pieces of a block's edge, two parted by a slot 1 deep and the third by a bore, the
    /// two beside the slot are picked for a chamfer of 2: one pair across a slot and one lone end.
    /// Both readings are on one balance: what they take together is enough, a unit less is not,
    /// though either alone has room to spare.
    #[test]
    fn the_lone_ends_and_the_slots_are_read_on_one_balance() {
        let mm = Length::from_mm;
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let at = |x0, y0, z0| Frame::new(Point3::new(x0, y0, z0), z, x).unwrap();
        let body = in_cx(|cx| {
            let block = |f: &Frame, s: [f64; 3], cx: &mut Cx<'_>| {
                scx_make::block(f, s.map(mm), cx).unwrap().body
            };
            let whole = block(&at(0.0, 0.0, 0.0), [60.0, 30.0, 20.0], cx);
            let slot = block(&at(19.0, -1.0, 19.0), [2.0, 40.0, 5.0], cx);
            let bore = scx_make::cylinder(&at(40.0, 0.0, -1.0), mm(0.8), mm(30.0), cx);
            let cut = boolean(&whole, &slot, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            boolean(&cut, &bore.unwrap().body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let on = |e: &EdgeId| {
            let m = edge_middle(&body, *e).unwrap();
            m.y.abs() < 1e-9 && (m.z - 20.0).abs() < 1e-9 && m.x < 39.0
        };
        let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).filter(on).collect();
        assert_eq!(edges.len(), 2);
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
            section: Section::Circle,
        }];
        // the work of each reading, and what the slots' gives, on the limit `limit`
        let read = |limit: u64| {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut forms = Forms::default();
            let ends = lone_ends(&body, &asks, &mut forms, &mut cx).unwrap();
            let first = cx.scratch.charged();
            let found = slots(&body, (&asks, UNASKED), &mut forms, first, &mut cx);
            (
                ends.len(),
                first,
                cx.scratch.charged() - first,
                found.map(|(s, _)| s.len()),
            )
        };
        let (ends, first, second, found) = read(u64::MAX / 2);
        assert_eq!((ends, found.unwrap()), (1, 1));
        assert!(first > 1 && second > 1, "{first} {second}");
        assert_eq!(read(first + second).3.unwrap(), 1);
        let short = read(first + second - 1).3;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
    }

    /// A block's edge parted by a slot 2 wide and 1 deep, a row of `posts` square posts in it from
    /// `from` behind the edge on, each against the left wall where `beside`; and a chamfer of 2.5 asked
    /// of both pieces.
    fn with_posts(posts: u32, from: f64, beside: bool) -> (Brep, [BlendAsk; 1]) {
        let mm = Length::from_mm;
        let body = in_cx(|cx| {
            let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
                let [x, y, z] = at;
                let (up, along) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
                let f = Frame::new(Point3::new(x, y, z), up, along).unwrap();
                scx_make::block(&f, size.map(mm), cx).unwrap().body
            };
            let whole = block([0.0; 3], [60.0, 30.0, 20.0], cx);
            let slot = block([29.0, -1.0, 19.0], [2.0, 40.0, 5.0], cx);
            let mut body = boolean(&whole, &slot, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            for i in 0..posts {
                let x = if beside { 28.5 } else { 29.5 };
                let post = block([x, from + f64::from(i), 18.0], [1.0, 0.5, 1.5], cx);
                body = boolean(&body, &post, BooleanOp::Union, cx).unwrap().body;
            }
            body
        });
        let on = |e: &EdgeId| {
            let m = edge_middle(&body, *e).unwrap();
            m.y.abs() < 1e-9 && (m.z - 20.0).abs() < 1e-9
        };
        let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).filter(on).collect();
        assert_eq!(edges.len(), 2);
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(2.5))),
            section: Section::Circle,
        }];
        (body, asks)
    }

    /// What the reading of the slots gives on the limit `limit`, and its work.
    fn read_slots(
        (body, asks): &(Brep, [BlendAsk; 1]),
        limit: u64,
        stop: &Stop,
    ) -> (u64, Result<usize, InsertError>) {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let found = slots(body, (asks, UNASKED), &mut Forms::default(), 0, &mut cx);
        (cx.scratch.charged(), found.map(|(s, _)| s.len()))
    }

    /// What stands in a slot is read on the call's budget: no grant short of the whole cost is an answer,
    /// nor is one past a stop, whether the post is past the blend, beside it or against the wall.
    #[test]
    fn a_short_grant_is_no_answer_about_a_post() {
        for (from, beside) in [(2.6, false), (2.6, true), (1.0, false), (1.0, true)] {
            let part = with_posts(1, from, beside);
            let (whole, found) = read_slots(&part, u64::MAX / 2, &Stop::new());
            assert_eq!(found.unwrap(), 1, "{from} {beside}");
            for limit in 0..whole {
                let found = read_slots(&part, limit, &Stop::new()).1;
                assert!(
                    matches!(&found, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{limit} of {whole}: {found:?}"
                );
            }
            assert_eq!(read_slots(&part, whole, &Stop::new()).1.unwrap(), 1);
            let set = Stop::new();
            set.set();
            let found = read_slots(&part, u64::MAX / 2, &set).1;
            assert!(
                matches!(&found, Err(e) if e.kind() == ErrorKind::Cancelled),
                "{found:?}"
            );
        }
    }

    /// Twenty posts cost more than ten times what two cost beside a slot with none.
    #[test]
    fn a_row_of_posts_costs_what_it_has() {
        for beside in [false, true] {
            let work = |posts| {
                let (work, found) =
                    read_slots(&with_posts(posts, 4.0, beside), u64::MAX / 2, &Stop::new());
                assert_eq!(found.unwrap(), 1, "{posts} {beside}");
                work
            };
            let [none, two, twenty] = [0, 2, 20].map(work);
            assert!(two > none, "{two} {none}");
            assert!(
                twenty - none >= 9 * (two - none),
                "{none} {two} {twenty} {beside}"
            );
        }
    }

    /// Whether the G2 blend of 2.5 takes something of `posts` from `from` behind the edge, on the limit
    /// `limit`, and the work of that question alone.
    fn g2_cuts(
        (part, slot): &(Brep, Slot),
        posts: u32,
        from: f64,
        (limit, stop): (u64, &Stop),
    ) -> (u64, Result<bool, InsertError>) {
        // what of the part stands in the slot
        let stood = in_cx(|cx| {
            let (up, along) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let at = Frame::new(Point3::new(29.0, from - 0.1, 19.0), up, along).unwrap();
            let size = [2.0, f64::from(posts) + 0.1, 1.0].map(Length::from_mm);
            let room = scx_make::block(&at, size, cx).unwrap().body;
            boolean(part, &room, BooleanOp::Intersect, cx).unwrap().body
        });
        assert_eq!(stood.faces().len(), 6 * posts as usize);
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let mut meter = Meter::new(&cx, 0, false, None).unwrap();
        let cut = slot.cuts(&stood, &mut meter, &mut cx);
        (cx.scratch.charged(), cut)
    }

    /// The part of [`with_posts`] and its slot, read for a round of continuous curvature.
    fn g2_slot(posts: u32, from: f64) -> (Brep, Slot) {
        let (body, [ask]) = with_posts(posts, from, false);
        let asks = [BlendAsk {
            size: Size::Radius(Length::from_mm(2.5)),
            section: Section::Smooth {
                order: scx_surface::blend::SmoothOrder::G2,
                fullness: scx_surface::blend::Fullness::EqualArea,
            },
            ..ask
        }];
        let (mut found, _) =
            in_cx(|cx| slots(&body, (&asks, UNASKED), &mut Forms::default(), 0, cx).unwrap());
        (body, found.remove(0))
    }

    /// Whether a post is clear of a blend of another section than a chamfer's or a circle's is told on the
    /// call's budget: no grant short of the whole cost is an answer, nor is a stop at any step of it. The
    /// posts end 0.5 under the top, where the chord is 2 behind the edge.
    #[test]
    fn a_short_grant_does_not_tell_a_post_clear() {
        for (from, cut) in [(2.1, false), (1.9, true)] {
            let part = g2_slot(1, from);
            let free = Stop::new();
            let (whole, told) = g2_cuts(&part, 1, from, (u64::MAX / 2, &free));
            assert_eq!(told.unwrap(), cut, "{from}");
            for limit in 0..whole {
                let told = g2_cuts(&part, 1, from, (limit, &free)).1;
                assert!(
                    matches!(&told, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{limit} of {whole}: {told:?}"
                );
            }
            assert_eq!(g2_cuts(&part, 1, from, (whole, &free)).1.unwrap(), cut);
            let steps = steps(&free, "pay", || {
                g2_cuts(&part, 1, from, (u64::MAX / 2, &free)).1.unwrap();
            });
            assert!(steps > 1, "{steps}");
            for after in 0..steps {
                let stop = Stop::new();
                let _fails = fail_after(&stop, ("pay", after));
                let told = g2_cuts(&part, 1, from, (u64::MAX / 2, &stop)).1;
                assert!(
                    matches!(&told, Err(e) if e.kind() == ErrorKind::Cancelled),
                    "{after} of {steps}: {told:?}"
                );
            }
        }
    }

    /// Eight posts more cost the same there, whatever stands in the slot already.
    #[test]
    fn a_row_of_posts_told_clear_costs_what_it_has() {
        let work = |posts| {
            let (work, cut) = g2_cuts(
                &g2_slot(posts, 2.1),
                posts,
                2.1,
                (u64::MAX / 2, &Stop::new()),
            );
            assert!(!cut.unwrap(), "{posts}");
            work
        };
        let [four, twelve, twenty] = [4, 12, 20].map(work);
        assert!(twelve > 2 * four, "{four} {twelve} {twenty}");
        assert!(
            (twenty - twelve).abs_diff(twelve - four) <= 8,
            "{four} {twelve} {twenty}"
        );
    }

    /// A wall on a plate of 400 sides, its window open at the wall's end, 3 high; the plate's top.
    fn dense() -> (Brep, FaceId) {
        let mm = Length::from_mm;
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let at = |x0, y0, z0| Frame::new(Point3::new(x0, y0, z0), z, x).unwrap();
        let body = in_cx(|cx| {
            let corner = |i: u32| {
                let a = core::f64::consts::TAU * f64::from(i % 400) / 400.0;
                Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
            };
            let ring = (0..400)
                .map(|i| Segment::line(corner(i), corner(i + 1)))
                .collect();
            let ring = Region::new(ring, vec![], cx.doc.resolution()).unwrap();
            let span = scx_make::Span::new(mm(0.0), mm(12.0));
            let plate = scx_make::extrude(&ring, &at(0.0, 0.0, 0.0), span, cx).unwrap();
            let wall = scx_make::block(&at(0.0, -20.0, 12.0), [20.0, 40.0, 30.0].map(mm), cx);
            let on = boolean(&plate.body, &wall.unwrap().body, BooleanOp::Union, cx).unwrap();
            let window = scx_make::block(&at(-5.0, 14.0, 7.0), [60.0, 6.0, 8.0].map(mm), cx);
            boolean(&on.body, &window.unwrap().body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let top = body
            .faces()
            .max_by_key(|f| f.loops().map(|l| l.uses().len()).sum::<usize>())
            .unwrap()
            .id();
        (body, top)
    }

    /// The one free end of the foot of [`dense`]'s wall at the window is refused; every step is paid
    /// before it is taken, so a short grant is heard within one edge's reading, wherever it ends.
    #[test]
    fn a_short_grant_is_heard_inside_a_dense_border() {
        let (body, _) = dense();
        let foot = |e: &EdgeId| {
            let m = edge_middle(&body, *e).unwrap();
            (m.x - 20.0).abs() < 1e-9 && (m.z - 12.0).abs() < 1e-9
        };
        let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).filter(foot).collect();
        assert_eq!(edges.len(), 1);
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(6.0))),
            section: Section::Circle,
        }];
        let read = |limit: u64, stop: &Stop| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let found = slots(&body, (&asks, UNASKED), &mut Forms::default(), 0, &mut cx);
            (cx.scratch.charged(), found.map(|(s, _)| s.len()))
        };
        let (whole, found) = read(u64::MAX / 2, &Stop::new());
        let refused = matches!(found, Err(InsertError::BesideOpening { .. }));
        assert!(refused, "{found:?}");
        assert!(whole > 400 * POINTS, "{whole}");
        for limit in (0..32).map(|i| whole * i / 32).chain([whole - 1]) {
            let (spent, found) = read(limit, &Stop::new());
            let short = matches!(found, Err(InsertError::Exhausted(_)));
            assert!(short, "{limit} of {whole}: {found:?}");
            assert!(spent <= limit + 64, "{spent} of {limit}");
        }
        let set = Stop::new();
        set.set();
        assert!(matches!(
            read(u64::MAX / 2, &set).1,
            Err(InsertError::Stopped)
        ));
    }

    /// What two surfaces meet in is theirs, wherever the vertex lies: one three ten-thousandths off them
    /// tells the same circle as the edge's other end.
    #[test]
    fn two_faces_tell_the_circle_or_the_line_between_them() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let round = |radius: f64, tan: f64| Quadric::Cone {
            origin: Point3::new(0.0, 0.0, 2.0),
            axis: z,
            radius,
            tan,
        };
        let flat = |normal: Vec3| Quadric::Plane {
            origin: Point3::new(5.0, -7.0, 12.0),
            normal,
        };
        let (at, onward) = (Point3::new(20.0003, 0.0, 12.0002), Vec3::new(0.0, 1.0, 0.0));
        let told = |p, q| Carrier::between([p, q], (at, onward), |r| 1e-6 * r);
        for (p, q) in [
            (round(20.0, 0.0), flat(z)),
            (flat(-z), round(20.0, 0.0)),
            (round(10.0, 1.0), flat(z)),
            (round(-30.0, 1.0), flat(z)),
        ] {
            let Some(Carrier::Circle(c, axis, r)) = told(p, q) else {
                panic!("{p:?} and {q:?} meet in a circle");
            };
            assert!(c.distance(Point3::new(0.0, 0.0, 12.0)) < 1e-12, "{c:?}");
            assert!(axis == z && (r - 20.0).abs() < 1e-12, "{axis:?} {r}");
            let way = told(p, q).unwrap().onward(at, onward);
            assert!((way - onward).length() < 1e-12, "{way:?}");
        }
        // two that are round and none flat: at the height of the end
        let Some(Carrier::Circle(c, _, r)) = told(round(10.0, 1.0), round(30.0, -1.0)) else {
            panic!("two cones about one axis meet in a circle");
        };
        assert!((c.z - 12.0002).abs() < 1e-12 && (r - 20.0002).abs() < 1e-9);
        // a flat face that leans a hair, told by a point far off: where it passes the axis
        let normal: Vec3 = Vec3::new(8e-7, 0.0, 1.0).normalized().unwrap().into();
        let origin = Point3::new(500.0, 0.0, 12.0 - 500.0 * 8e-7);
        let Some(Carrier::Circle(c, ..)) =
            told(round(20.0, 0.0), Quadric::Plane { origin, normal })
        else {
            panic!("a face that leans a hair is square to the axis");
        };
        assert!((c.z - 12.0).abs() < 1e-9, "{c:?}");
        // along the axis, and between two planes, a line that runs on the way asked
        let x = Vec3::new(1.0, 0.0, 0.0);
        for (p, q, d) in [
            (round(20.0, 0.0), flat(x), z),
            (flat(x), flat(z), Vec3::new(0.0, 1.0, 0.0)),
        ] {
            for d in [d, -d] {
                let on = Carrier::between([p, q], (at, d), |r| 1e-6 * r);
                assert!(
                    matches!(on, Some(Carrier::Line(e, _)) if (e - d).length() < 1e-12),
                    "{on:?} for {d:?}"
                );
            }
        }
        // an ellipse, a cone's hyperbola, and one plane twice: neither
        let leaning = Vec3::new(0.0, -0.1, 1.0).normalized().unwrap().into();
        assert!(told(round(20.0, 0.0), flat(leaning)).is_none());
        assert!(told(round(10.0, 1.0), flat(x)).is_none());
        assert!(told(flat(z), flat(z)).is_none());
    }

    /// The strip over a ceiling `d` under a round's top is thinner than the resolution below the one
    /// limit of [`thin_strip`], whose equality is out, and its cap sound up to the other, ten times the
    /// resolution, with nothing taken off.
    #[test]
    fn a_strip_is_thin_by_its_width_and_its_length() {
        let (body, _) = dense();
        let stop = Stop::new();
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let t = doc.resolution().zone().mm();
        let at = Point3::new(20.0, 14.0, 12.0);
        for r in [20.0 * t, 0.5, 3.0, 100.0] {
            let thin = thin_strip(&body, (at, r), &cx).unwrap();
            assert_eq!(thin.long.to_bits(), (10.0 * t).to_bits());
            // d^2 / (r + sqrt(r^2 - d^2)), with no difference of near numbers
            let wide = |d: f64| d * d / (r + (r * r - d * d).sqrt());
            assert!(
                wide(thin.wide) < t && wide(thin.wide + 1e-11) > t,
                "{r}: {thin:?}"
            );
        }
        assert!(thin_strip(&body, (at, t), &cx).is_none());
    }

    /// A dip is found, or left open, where coordinates are so large that the hull's own rounding is over
    /// the resolution: an arch at x = 2^35 sags to 0.00051 under a rail of 6 between two readings over
    /// it. One 0.02 over the rail is told clear there, by a round's rail and a chamfer's alike.
    #[test]
    fn a_dip_is_no_less_one_far_out() {
        let (body, top) = dense();
        let stop = Stop::new();
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let edge = body.edges().next().unwrap().id();
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let six = Length::from_mm(6.0);
        for size in [Size::Radius(six), Size::Chamfer(Chamfer::Equal(six))] {
            let ask = BlendAsk {
                edges: vec![edge],
                size,
                section: Section::Circle,
            };
            for (far, bottom, dips) in [
                (0.0, 17.96, true),
                (34_359_738_368.0, 17.999_486_459_960_853, true),
                (34_359_738_368.0, 17.96, true),
                (0.0, 18.02, false),
                (34_359_738_368.0, 18.02, false),
            ] {
                let end = End {
                    edge,
                    v: body.edge(edge).unwrap().ends()[0],
                    faces: [top; 2],
                    wall: top,
                    at: Point3::new(far, 14.0, 12.0),
                    onward: y,
                    ask: &ask,
                    on: Carrier::Line(y, 0.0),
                };
                let sides = [Side::Flat(z), Side::Flat(x)];
                let feet = Feet::of(&ask, edge, [top; 2], &sides).unwrap();
                let corners = about(&sides, y, feet, Bend::Concave).unwrap();
                let rail = rails(&sides, &corners).unwrap()[1];
                assert!((rail - z * 6.0).length() < 1e-9, "{rail:?}");
                // from -0.48 round the bottom to the window's far side
                let sin = fmath::sin(0.48);
                let centre = Point3::new(far, 14.0 + 5.0 * sin, bottom + 5.0);
                let frame = Frame::new(centre, x, -z).unwrap();
                let arch = Curve::Circle(
                    scx_curve::Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap(),
                );
                let interval = Extent1d::new(-0.48, fmath::asin(1.2 - sin)).unwrap();
                let fine = resolved(&body, end.at, 6.0, &cx);
                let (mut forms, mut budget) = (Forms::default(), Budget::new(u64::MAX / 2));
                let mut reader = Reader::new(&body, &mut forms, &mut budget);
                let mut found = false;
                for t in [0.0, 0.25, 0.5, 0.75] {
                    let ends = [t, t + 0.25]
                        .map(|t| end.height(arch.point(interval.evaluate(t)), rail).unwrap());
                    assert!(
                        ends.iter().all(|h| *h > 6.0 - fine),
                        "{far} {bottom}: {ends:?}"
                    );
                    let dip = reader
                        .dip(&end, (&arch, interval), [t, t + 0.25], (rail, fine), &cx)
                        .unwrap();
                    found |= !matches!(dip, Dip::None);
                }
                assert_eq!(found, dips, "{far} {bottom}");
            }
        }
    }

    /// A stop set while a border of 400 edges is read ends it at the next edge; and a surface with
    /// nothing past the end is told so only after every border is read and paid.
    #[test]
    fn a_dense_border_is_read_an_edge_at_a_time() {
        let (body, top) = dense();
        let stop = Stop::new();
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (mut forms, mut budget) = (Forms::default(), Budget::new(u64::MAX / 2));
        let mut reader = Reader::new(&body, &mut forms, &mut budget);
        let edge = body.edges().next().unwrap().id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        };
        // every place of the part lies behind this end
        let end = End {
            edge,
            v: body.edge(edge).unwrap().ends()[0],
            faces: [top; 2],
            wall: top,
            at: Point3::new(1000.0, 0.0, 12.0),
            onward: Vec3::new(1.0, 0.0, 0.0),
            ask: &ask,
            on: Carrier::Other,
        };
        assert!(
            !reader
                .goes_past(&end, (top, end.onward), (1e-5, 1e-5), &cx)
                .unwrap()
        );
        let uses: usize = body
            .faces()
            .flat_map(scx_brep::Face::loops)
            .map(|l| l.uses().len())
            .sum();
        let faces = body.faces().count();
        assert_eq!(reader.budget.used(), POINTS * uses as u64 + faces as u64);
        let mut read = 0;
        let stopped = reader.along_border(top, &cx, |_| {
            read += 1;
            if read == 500 {
                stop.set();
            }
        });
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
        assert_eq!(read, 500);
    }
}
