// Written for solidcorex. Apache-2.0.
//! The corners of a low top whose edges are blended wider than its walls are high (rows `PF9559`
//! and `PF9560`): a pad on a plate, its top edges and the uprights between them asked
//! in one request.
//!
//! **The case.** The walls of a flat top `F` stand square to it and all end `h` below it, on a
//! flat face that runs out from them. A block's own bottom is none: its corners are left to the
//! routes after this one, which build or refuse them by rules of their own. Two top edges and the upright between them are rounded at
//! `r >= h`: the rounds' rails on the walls lie at or past the walls' ends, so the crease trim has
//! one region for each round and none for the ball between the three, and refuses.
//!
//! **Rolled past.** The blend is the one of a column with the outline of `F` and walls long enough
//! to hold every rail. What it takes off that column, down to the depth `h`, comes off the part.
//! Below `h` nothing is taken: the plate's top cuts the ball as it cuts the rounds beside it.
//!
//! **Kept** ([`EdgeOverflow::KeepGrooveRim`], a request of several edges asked to keep edges):
//! where two of the top edges meet at a corner and their walls end on a foot, each ball is tangent
//! to `F` and passes through its wall's foot ([`crate::outline`]). In the section its centre lies
//! `c = sqrt(r^2 - (r - h)^2)` in from the wall, `r - c` nearer than a ball tangent to the wall. So
//! it is the ball tangent to that wall moved out by `r - c`, and the kept blend is the rolled one
//! of the column whose walls beside the kept edges stand that much further out. A corner whose upright
//! is not asked is the mitre of the two kept rounds. Where the upright is, at a radius `R`, the foot
//! keeps its arc `R` and the ball turns about that arc's axis, its centre `R - c` from it: a torus,
//! which takes the place of the mitre in the wedge between the arc's two ends ([`Turned`]). At an
//! inner corner the ball would swing about the upright itself, which is no blend of the column: the
//! request rolls past. So does one whose arc on `F`, of `R - c`, is short: the ball lies on `F`
//! within the approximation tolerance `t` as far as `sqrt(2 r t)` from the arc, and an arc within
//! four times that of its axis leaves the torus, a net, to a Boolean that cuts it in some
//! directions of the part and not in others. The four is measured: ten directions, walls of 1 to 10. On
//! walls of a half and less some directions are still refused.
//! The region is cut to the outline of `F`, so nothing beside the walls is touched.
//!
//! **Decided** ([`plan`]) before anything is built, from the topology and closed forms: `F` a plane
//! face, its outer loop lines and arcs, and every wall beside a picked edge a plane or a cylinder
//! square to it, without a window, ending at the one depth. A hole down through `F` stays a
//! hole through the blend; anything standing on `F` leaves the request to the routes after this one.
//! So does a picked upright that turns inward, a size other than a radius or an equal chamfer,
//! and any corner or turn style asked for. Chamfers are rolled past only: a kept one's
//! angle would change.
//!
//! **Other picks**, off the column by more than their own reach and this blend's, are blended after,
//! on the body it leaves. One nearer leaves the whole request to the routes after this one.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, carried, marked};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, VertexId};
use scx_curve::Curve;
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::cliff::outward_at;
use crate::crease::{CreaseError, solids};
use crate::insert::reported;
use crate::keep_features::{carry_made, operand_origins};
use crate::made_corner::CornerShape;
use crate::outline::DIR_TOL;
use crate::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerChoice, EdgeOverflow, EdgeRoll, InsertError,
    MadeBlend, MadeCorner, MadeFace, Overflow, RollWhy, Size, TurnChoice, WallFoot,
};

/// One edge of the top's outer loop, counter-clockwise about the top's outward normal.
#[derive(Clone, Copy)]
struct Side {
    edge: EdgeId,
    /// The vertex it starts at.
    from: VertexId,
    wall: FaceId,
    start: Point2,
    end: Point2,
    /// An arc's centre, and whether it runs counter-clockwise.
    arc: Option<(Point2, bool)>,
    /// How far out the blend's column has this wall.
    out: f64,
}

/// A picked upright.
struct Upright {
    edge: EdgeId,
    /// The place of its corner in the outline: the side that starts there.
    at: usize,
    ask: usize,
    size: f64,
}

/// A low top whose corners' blends this route builds.
pub(crate) struct LowTop {
    frame: Frame,
    sides: Vec<Side>,
    /// The picked top edges: the place in `sides`, the ask, the size.
    tops: Vec<(usize, usize, f64)>,
    uprights: Vec<Upright>,
    /// How high the walls are.
    height: f64,
    /// The feet kept, by the top edge: none where the blend rolls past.
    feet: BTreeMap<EdgeId, EdgeId>,
    kept: bool,
}

/// The size of an ask this route builds: a ball's radius or an equal chamfer's distance, which is
/// how far down a square wall it reaches.
fn reach(ask: &BlendAsk) -> Option<f64> {
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(d.mm()),
        _ => None,
    }
}

/// The first low top of the request (module docs); `None` leaves it to the routes after this one.
// perf: PF9559: for a request of two picks or more, the topology round each picked edge's plane faces
pub(crate) fn plan(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Option<LowTop> {
    if !(opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.turn == TurnChoice::default()
        && opts.corner == CornerChoice::default()
        && opts.wall_foot == WallFoot::Stop)
    {
        return None;
    }
    let mut picked: BTreeMap<EdgeId, (usize, f64)> = BTreeMap::new();
    for (i, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            // the size of a pick this route does not build is read only where it lies on the column
            picked.insert(e, (i, reach(ask).unwrap_or(f64::NAN)));
        }
    }
    if picked.len() < 2 {
        return None;
    }
    let tops: BTreeSet<FaceId> = picked
        .keys()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    tops.into_iter()
        .find_map(|top| LowTop::on(body, top, asks, &picked, opts))
}

impl LowTop {
    fn on(
        body: &Brep,
        top: FaceId,
        asks: &[BlendAsk],
        picked: &BTreeMap<EdgeId, (usize, f64)>,
        opts: &BlendOptions,
    ) -> Option<Self> {
        let tol = body.resolution().approx().mm();
        let face = body.face(top)?;
        if !matches!(face.surface(), Surface::Plane(_)) {
            return None;
        }
        let mut loops = face.loops();
        let outer = loops.next()?;
        // two picked edges of the outer loop at least, before anything else is read
        if outer
            .uses()
            .filter(|u| picked.contains_key(&u.edge().id()))
            .count()
            < 2
        {
            return None;
        }
        let first = outer.uses().next()?;
        let (o, q) = (first.start().point(), first.end().point());
        let n = outward_at(body, top, o)?;
        let frame = Frame::new(o, n, q - o)?;
        let sides = sides_of(
            body,
            top,
            outer.uses().map(|u| {
                (
                    u.edge().id(),
                    [
                        (u.start().id(), u.start().point()),
                        (u.end().id(), u.end().point()),
                    ],
                )
            }),
            &frame,
        )?;
        // what stands on the top is in the way; what is cut down into it is not
        for l in loops {
            for u in l.uses() {
                let other = u.edge().fins().map(|f| f.face).find(|f| *f != top)?;
                let above = |p: Point3| (p - o).dot(n) > tol;
                if body
                    .face(other)?
                    .uses()
                    .any(|w| above(w.start().point()) || w.edge().middle().is_some_and(above))
                {
                    return None;
                }
            }
        }
        let count = sides.len();
        let tops: Vec<(usize, usize, f64)> = sides
            .iter()
            .enumerate()
            .filter_map(|(k, s)| picked.get(&s.edge).map(|(i, r)| (k, *i, *r)))
            .collect();
        let uprights: Vec<Upright> = sides
            .iter()
            .enumerate()
            .flat_map(|(k, s)| {
                let around = |e: EdgeId| sides.iter().any(|x| x.edge == e);
                body.vertex(s.from)
                    .into_iter()
                    .flat_map(|v| v.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
                    .filter(move |e| !around(*e))
                    .filter_map(move |e| {
                        picked.get(&e).map(|(ask, size)| Upright {
                            edge: e,
                            at: k,
                            ask: *ask,
                            size: *size,
                        })
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        // the walls beside the picks, square and all of one height
        let before = |k: usize| (k + count - 1) % count;
        let beside: BTreeSet<usize> = tops
            .iter()
            .map(|t| t.0)
            .chain(uprights.iter().flat_map(|u| [before(u.at), u.at]))
            .collect();
        let mut height: Option<f64> = None;
        for &k in &beside {
            let h = wall_height(body, sides.get(k)?, &sides, &frame, tol)?;
            if height.is_some_and(|was| (was - h).abs() > tol) {
                return None;
            }
            height = height.or(Some(h));
        }
        let height = height?;
        // a wall a blend ends on is square too
        for t in &tops {
            for k in [before(t.0), (t.0 + 1) % count] {
                if !square(body, sides.get(k)?.wall, n) {
                    return None;
                }
            }
        }
        for u in &uprights {
            let ends = body.edge(u.edge)?.ends();
            let mut down = ends.iter().filter_map(|v| body.vertex(*v)).map(|v| {
                let d = v.point() - o;
                -d.dot(n)
            });
            let deepest = down.by_ref().fold(0.0, f64::max);
            // it turns outward, and runs the wall's whole height
            let (a, b) = (sides.get(before(u.at))?, sides.get(u.at)?);
            if (deepest - height).abs() > tol || a.leaves(true).cross(b.leaves(false)) <= DIR_TOL {
                return None;
            }
        }
        let reads = tops
            .iter()
            .map(|t| t.2)
            .chain(uprights.iter().map(|u| u.size));
        if reads.into_iter().any(f64::is_nan) {
            return None;
        }
        let has = |k: usize| tops.iter().any(|t| t.0 == k);
        let wide = |k: usize| tops.iter().any(|t| t.0 == k && t.2 >= height - tol);
        let own = Self {
            frame,
            sides,
            tops: tops.clone(),
            uprights,
            height,
            feet: BTreeMap::new(),
            kept: false,
        };
        // a block's own bottom is no foot: its corners belong to the routes after this one
        if beside.iter().any(|&k| {
            own.sides
                .get(k)
                .and_then(|s| own.foot_of(body, s, tol))
                .is_none()
        }) {
            return None;
        }
        if !own.others_clear(body, asks, picked) {
            return None;
        }
        if opts.edge_overflow == EdgeOverflow::KeepGrooveRim
            && let Some(kept) = own.keeping(body, asks, tol)
        {
            return Some(kept);
        }
        // three picks at a corner, one of the tops as wide as its wall is high: with fewer the
        // crease trim mitres the rounds
        own.uprights
            .iter()
            .any(|u| {
                let (a, b) = (before(u.at), u.at);
                has(a) && has(b) && (wide(a) || wide(b))
            })
            .then_some(own)
    }

    /// The top with every wide round ending on its wall's foot, where two of them meet at a corner.
    fn keeping(&self, body: &Brep, asks: &[BlendAsk], tol: f64) -> Option<Self> {
        let count = self.sides.len();
        let before = |k: usize| (k + count - 1) % count;
        let mut out = BTreeMap::new();
        let mut feet = BTreeMap::new();
        for &(k, ask, r) in &self.tops {
            if r <= self.height + tol {
                continue;
            }
            if asks.get(ask)?.section != Section::Circle || r < self.height / 2.0 {
                return None;
            }
            let side = self.sides.get(k)?;
            feet.insert(side.edge, self.foot_of(body, side, tol)?);
            let up = r - self.height;
            out.insert(k, r - ((r - up) * (r + up)).sqrt());
        }
        let moved = |k: usize| out.get(&k).copied();
        if !(0..count).any(|k| moved(before(k)).is_some() && moved(k).is_some()) {
            return None;
        }
        // at an inner corner the ball swings about the upright, which stands where it does whether the
        // walls beside it are moved out or not: not the blend of the column moved
        for k in 0..count {
            let (a, b) = (self.sides.get(before(k))?, self.sides.get(k)?);
            if (moved(before(k)).is_some() || moved(k).is_some())
                && a.leaves(true).cross(b.leaves(false)) < -DIR_TOL
            {
                return None;
            }
        }
        // a round upright keeps its arc at the foot between two rounds kept alike, and only there
        for u in &self.uprights {
            let (a, b) = (before(u.at), u.at);
            let line = |k: usize| self.sides.get(k).is_some_and(|s| s.arc.is_none());
            let alike = matches!((moved(a), moved(b)), (Some(x), Some(y)) if (x - y).abs() <= tol);
            let c = self.size_at(b) - moved(b).unwrap_or(0.0);
            if u.size - c <= 4.0 * (2.0 * self.size_at(b) * tol).sqrt() {
                return None;
            }
            if !alike || !line(a) || !line(b) || asks.get(u.ask)?.section != Section::Circle {
                return None;
            }
        }
        // the arcs of two uprights leave some of the side between them
        for (k, s) in self.sides.iter().enumerate() {
            let taken = |k: usize| -> Option<f64> {
                let u = self.uprights.iter().find(|u| u.at == k);
                u.map_or(Some(0.0), |u| Some(u.size * fmath::tan(self.half_turn(k)?)))
            };
            let whole = (s.end - s.start).length();
            if taken(k)? + taken((k + 1) % count)? >= whole - 4.0 * tol {
                return None;
            }
        }
        let sides = self
            .sides
            .iter()
            .enumerate()
            .map(|(k, s)| Side {
                out: moved(k).unwrap_or(0.0),
                ..*s
            })
            .collect();
        Some(Self {
            frame: self.frame,
            sides,
            tops: self.tops.clone(),
            uprights: self.uprights.iter().map(|u| Upright { ..*u }).collect(),
            height: self.height,
            feet,
            kept: true,
        })
    }

    /// The size asked of the top edge at `k`, 0 where none is.
    fn size_at(&self, k: usize) -> f64 {
        self.tops.iter().find(|t| t.0 == k).map_or(0.0, |t| t.2)
    }

    /// Half the angle the outline turns by at the corner `k`.
    fn half_turn(&self, k: usize) -> Option<f64> {
        let count = self.sides.len();
        let a = self.sides.get((k + count - 1) % count)?.leaves(true);
        let b = self.sides.get(k)?.leaves(false);
        Some(fmath::atan2(a.cross(b), a.dot(b)) / 2.0)
    }

    /// The one edge the wall of `side` ends on, where a flat face runs out from it there.
    fn foot_of(&self, body: &Brep, side: &Side, tol: f64) -> Option<EdgeId> {
        let n: Vec3 = self.frame.z().into();
        let low = |p: Point3| ((p - self.frame.origin()).dot(n) + self.height).abs() <= tol;
        let mut at = body
            .face(side.wall)?
            .uses()
            .filter(|u| low(u.start().point()) && low(u.end().point()));
        let (foot, None) = (at.next()?, at.next()) else {
            return None;
        };
        let e = foot.edge();
        let floor = e.fins().map(|f| f.face).find(|f| *f != side.wall)?;
        let plane = matches!(body.face(floor)?.surface(), Surface::Plane(_));
        let up = outward_at(body, floor, e.middle()?)?;
        (plane && up.dot(n) > 0.0 && up.cross(n).length() <= DIR_TOL).then(|| e.id())
    }

    /// Whether every pick off the column stands clear of it by both blends' reach.
    fn others_clear(
        &self,
        body: &Brep,
        asks: &[BlendAsk],
        picked: &BTreeMap<EdgeId, (usize, f64)>,
    ) -> bool {
        let mine = self.edges();
        let most = self
            .tops
            .iter()
            .map(|t| t.2)
            .chain(self.uprights.iter().map(|u| u.size))
            .fold(0.0, f64::max);
        let n: Vec3 = self.frame.z().into();
        let around = self
            .sides
            .iter()
            .flat_map(|s| {
                let on = |p: Point2| self.lift(p);
                // an arc lies within its circle
                let arc = s.arc.map(|(c, _)| {
                    let r = (s.start - c).length();
                    let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
                    let m = on(c);
                    [
                        m + (x + y) * r,
                        m + (x - y) * r,
                        m - (x + y) * r,
                        m - (x - y) * r,
                    ]
                });
                [on(s.start), on(s.end)]
                    .into_iter()
                    .chain(arc.into_iter().flatten())
            })
            .flat_map(|p| [p, p - n * self.height])
            .collect::<Vec<_>>();
        let column = bounds(&around);
        picked
            .iter()
            .filter(|(e, _)| !mine.contains(e))
            .all(|(e, (i, _))| {
                let Some(EdgeShape::Curve { curve, interval }) =
                    body.edge(*e).map(scx_brep::Edge::shape)
                else {
                    return false;
                };
                let points = match curve {
                    Curve::Line(_) => {
                        vec![curve.point(interval.min()), curve.point(interval.max())]
                    }
                    Curve::Circle(c) => {
                        let (m, r) = (c.frame().origin(), c.radius().mm());
                        vec![m + Vec3::new(r, r, r), m - Vec3::new(r, r, r)]
                    }
                    _ => return false,
                };
                let Some(size) = asks.get(*i).map(|a| a.size.scale().mm()) else {
                    return false;
                };
                let other = bounds(&points);
                // twice each: a blend reaches further than its size where its faces meet at a slant
                let clear = 2.0 * (most + size);
                let ([a, b], [c, d]) = (column, other);
                let apart =
                    |hi: [f64; 3], lo: [f64; 3]| hi.into_iter().zip(lo).any(|(h, l)| h + clear < l);
                apart(b, c) || apart(d, a)
            })
    }

    /// The picks this route builds.
    fn edges(&self) -> BTreeSet<EdgeId> {
        self.tops
            .iter()
            .filter_map(|t| self.sides.get(t.0).map(|s| s.edge))
            .chain(self.uprights.iter().map(|u| u.edge))
            .collect()
    }

    /// The point of the top at `p` of its outline's plane.
    fn lift(&self, p: Point2) -> Point3 {
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        self.frame.origin() + x * p.x + y * p.y
    }

    /// The outline of the column blended, and the middle of each of its sides; `None` where the sides
    /// moved out do not meet, or one has nothing left.
    fn moved(&self, tol: f64) -> Option<(Vec<Segment>, Vec<Point2>)> {
        let count = self.sides.len();
        let corners: Vec<Point2> = (0..count)
            .map(|k| {
                let before = self.sides.get((k + count - 1) % count)?;
                before.meets(self.sides.get(k)?, tol)
            })
            .collect::<Option<_>>()?;
        self.sides
            .iter()
            .enumerate()
            .map(|(k, s)| {
                let (start, end) = (*corners.get(k)?, *corners.get((k + 1) % count)?);
                if s.arc.is_none() && (end - start).dot(s.end - s.start) <= 0.0 {
                    return None;
                }
                Some((s.segment(start, end), middle_of(start, end, s.arc)?))
            })
            .collect::<Option<Vec<_>>>()
            .map(|v| v.into_iter().unzip())
    }

    /// The wedge at the picked upright `u` between the ends of its arc at the foot, and the section the
    /// kept ball leaves standing in it, turned about the arc's axis.
    fn turned(&self, u: &Upright) -> Option<Turned> {
        let count = self.sides.len();
        let (a, b) = (
            self.sides.get((u.at + count - 1) % count)?,
            self.sides.get(u.at)?,
        );
        let (da, db) = (a.leaves(true), b.leaves(false));
        let back = u.size * fmath::tan(self.half_turn(u.at)?);
        let corner = b.start;
        let (from, to) = (corner - da * back, corner + db * back);
        let centre = from + Vec2::new(-da.y, da.x) * u.size;
        let r = self.size_at(u.at);
        // how far in the ball's centre is from the arc
        let c = r - b.out;
        let line = |start, end| Segment::Line { start, end };
        let wedge = vec![
            line(centre, from),
            line(from, corner),
            line(corner, to),
            line(to, centre),
        ];
        // out from the axis, and up it: what the ball leaves standing
        let q = Point2::new;
        let (low, rest) = (-self.height, u.size - c);
        let section = vec![
            line(q(0.0, 0.0), q(0.0, low)),
            line(q(0.0, low), q(u.size, low)),
            Segment::Arc {
                centre: q(rest, -r),
                start: q(u.size, low),
                end: q(rest, 0.0),
                sense: Sense::Forward,
            },
            line(q(rest, 0.0), q(0.0, 0.0)),
        ];
        // its seam away from the wedge
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        let away = centre - corner;
        let x = x * away.x + y * away.y;
        let frame = Frame::new(self.lift(centre), x.cross(self.frame.z().into()), x)?;
        Some(Turned {
            wedge,
            section,
            frame,
        })
    }
}

/// The corner of kept rounds about a round upright's axis ([`LowTop::turned`]).
struct Turned {
    wedge: Vec<Segment>,
    section: Vec<Segment>,
    /// The section's plane: out from the axis along x, up it along y.
    frame: Frame,
}

impl Side {
    /// The side's own curve from `start` to `end`.
    const fn segment(&self, start: Point2, end: Point2) -> Segment {
        match self.arc {
            None => Segment::Line { start, end },
            Some((centre, ccw)) => Segment::Arc {
                centre,
                start,
                end,
                sense: if ccw { Sense::Forward } else { Sense::Reversed },
            },
        }
    }

    /// The unit direction along the side at its end, or at its start.
    fn leaves(&self, end: bool) -> Vec2 {
        let d = match self.arc {
            None => self.end - self.start,
            Some((c, ccw)) => {
                let r = if end { self.end } else { self.start } - c;
                if ccw {
                    Vec2::new(-r.y, r.x)
                } else {
                    Vec2::new(r.y, -r.x)
                }
            }
        };
        d * (1.0 / d.length())
    }

    /// Where the side moved out ends and `next` moved out starts.
    fn meets(&self, next: &Self, tol: f64) -> Option<Point2> {
        let corner = next.start;
        if self.out == 0.0 && next.out == 0.0 {
            return Some(corner);
        }
        let (d, e) = (self.leaves(true), next.leaves(false));
        let right = |d: Vec2| Vec2::new(d.y, -d.x);
        if d.cross(e).abs() <= 1e-6 {
            // they run on smoothly: the corner moves with both or is torn
            return (d.dot(e) > 0.0 && (self.out - next.out).abs() <= tol)
                .then(|| corner + right(d) * self.out);
        }
        // the corner by the tangents, then Newton on the two distances
        let mut p = corner;
        for _ in 0..32 {
            let (fa, ga) = self.off(p)?;
            let (fb, gb) = next.off(p)?;
            let det = ga.cross(gb);
            if det.abs() <= DIR_TOL {
                return None;
            }
            let step = Vec2::new((fb * ga.y - fa * gb.y) / det, (fa * gb.x - fb * ga.x) / det);
            p += step;
            if step.length() <= f64::EPSILON * (1.0 + p.to_vec().length()) * 8.0 {
                break;
            }
        }
        let near = |s: &Self| s.off(p).is_some_and(|(f, _)| f.abs() <= tol * 1e-3);
        (near(self) && near(next)).then_some(p)
    }

    /// How far outside the side moved out `p` lies, and the direction that grows in.
    fn off(&self, p: Point2) -> Option<(f64, Vec2)> {
        match self.arc {
            None => {
                let d = self.leaves(true);
                let right = Vec2::new(d.y, -d.x);
                Some(((p - self.start).dot(right) - self.out, right))
            }
            Some((c, ccw)) => {
                let (r, v) = ((self.start - c).length(), p - c);
                let l = v.length();
                if l <= DIR_TOL {
                    return None;
                }
                let sign = if ccw { 1.0 } else { -1.0 };
                let to = r + sign * self.out;
                (to > 0.0).then(|| (sign * (l - to), v * (sign / l)))
            }
        }
    }
}

/// The middle of a line, or of an arc about its centre.
fn middle_of(start: Point2, end: Point2, arc: Option<(Point2, bool)>) -> Option<Point2> {
    let Some((c, ccw)) = arc else {
        return Some(start + (end - start) * 0.5);
    };
    let (a, b) = (start - c, end - c);
    let sum = a + b;
    let r = a.length();
    // the half turn's middle is square to its chord; a longer arc's is across from the sum
    let (from, to) = if ccw { (a, b) } else { (b, a) };
    let across = to - from;
    let square = Vec2::new(across.y, -across.x);
    let m = if square.length() > r {
        square
    } else if from.cross(to) < 0.0 {
        sum * -1.0
    } else {
        sum
    };
    let l = m.length();
    (l > 0.0).then(|| c + m * (r / l))
}

/// The corners of the box about `points`, by the axes.
fn bounds(points: &[Point3]) -> [[f64; 3]; 2] {
    points.iter().fold(
        [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]],
        |[lo, hi], p| {
            let q = [p.x, p.y, p.z];
            [
                [lo[0].min(q[0]), lo[1].min(q[1]), lo[2].min(q[2])],
                [hi[0].max(q[0]), hi[1].max(q[1]), hi[2].max(q[2])],
            ]
        },
    )
}

/// An edge of a loop with its ends in the loop's order.
type Walked = (EdgeId, [(VertexId, Point3); 2]);

/// The top's outer loop in `frame`'s plane, counter-clockwise; `None` where an edge of it is neither
/// a line nor a circle's arc.
fn sides_of(
    body: &Brep,
    top: FaceId,
    walk: impl Iterator<Item = Walked>,
    frame: &Frame,
) -> Option<Vec<Side>> {
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let flat = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(x), d.dot(y))
    };
    let mut sides = Vec::new();
    let mut area = 0.0;
    for (edge, [(v, a), (w, b)]) in walk {
        let e = body.edge(edge)?;
        let mut beside = e.fins().map(|f| f.face).filter(|f| *f != top);
        let (Some(wall), None) = (beside.next(), beside.next()) else {
            return None;
        };
        if v == w {
            return None;
        }
        let (start, end, mid) = (flat(a), flat(b), flat(e.middle()?));
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            return None;
        };
        let arc = match curve {
            Curve::Line(_) => None,
            Curve::Circle(c) => {
                let c = flat(c.frame().origin());
                Some((c, (start - c).cross(mid - c) > 0.0))
            }
            _ => return None,
        };
        area += start.to_vec().cross(mid.to_vec()) + mid.to_vec().cross(end.to_vec());
        sides.push((
            Side {
                edge,
                from: v,
                wall,
                start,
                end,
                arc,
                out: 0.0,
            },
            w,
        ));
    }
    if area < 0.0 {
        sides.reverse();
        for (s, w) in &mut sides {
            core::mem::swap(&mut s.start, &mut s.end);
            core::mem::swap(&mut s.from, w);
            s.arc = s.arc.map(|(c, ccw)| (c, !ccw));
        }
    }
    (sides.len() > 1).then(|| sides.into_iter().map(|s| s.0).collect())
}

/// Whether `wall` is a plane or a cylinder square to a plane of unit normal `n`.
fn square(body: &Brep, wall: FaceId, n: Vec3) -> bool {
    match body.face(wall).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Vec3::from(p.frame().z()).dot(n).abs() <= DIR_TOL,
        Some(Surface::Cylinder(c)) => Vec3::from(c.frame().z()).cross(n).length() <= DIR_TOL,
        _ => false,
    }
}

/// How far down the wall of `side` ends, where it is square to the top, has no window and all of
/// its boundary runs along the top, straight down, or at that one depth.
fn wall_height(body: &Brep, side: &Side, sides: &[Side], frame: &Frame, tol: f64) -> Option<f64> {
    let n: Vec3 = frame.z().into();
    if !square(body, side.wall, n) {
        return None;
    }
    let face = body.face(side.wall)?;
    let mut loops = face.loops();
    let (outer, None) = (loops.next()?, loops.next()) else {
        return None;
    };
    let down = |p: Point3| (frame.origin() - p).dot(n);
    let height = outer
        .uses()
        .map(|u| down(u.start().point()))
        .fold(0.0, f64::max);
    if height <= tol {
        return None;
    }
    for u in outer.uses() {
        let at = [
            down(u.start().point()),
            down(u.end().point()),
            down(u.edge().middle()?),
        ];
        let level = |h: f64| at.iter().all(|d| (d - h).abs() <= tol);
        let of_top = sides.iter().any(|s| s.edge == u.edge().id());
        let upright = (at[0].min(at[1])).abs() <= tol
            && (at[0].max(at[1]) - height).abs() <= tol
            && (u.end().point() - u.start().point()).cross(n).length() <= tol;
        if !(of_top || level(height) || upright) {
            return None;
        }
    }
    Some(height)
}

/// The edge of `body` whose middle is at `p`.
fn edge_at(body: &Brep, p: Point3, tol: f64) -> Option<EdgeId> {
    body.edges()
        .find(|e| e.middle().is_some_and(|m| (m - p).length() <= tol))
        .map(scx_brep::Edge::id)
}

/// What a face the blend made stands for on the part: a made face of the column's blend, a corner of
/// it, or the corner of kept rounds about an upright, each by its place.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stands {
    Blend(usize),
    Corner(usize),
    Turn(usize),
}

/// What the faces of `done` stand for, given what its operands' stood for.
fn stood<K>(
    done: &Done<K>,
    first: &BTreeMap<FaceId, Stands>,
    second: &BTreeMap<FaceId, Stands>,
) -> BTreeMap<FaceId, Stands> {
    let mut out = BTreeMap::new();
    for (f, s) in first {
        let kept = done.changes.faces.kept(*f).into_iter();
        out.extend(
            kept.filter(|g| done.body.face(*g).is_some())
                .map(|g| (g, *s)),
        );
    }
    for (f, s) in second {
        out.extend(from_tool(done, *f).into_iter().map(|g| (g, *s)));
    }
    out
}

/// `body` with the picks of `low` built (module docs), and then the other picks by `rest`.
///
/// # Errors
///
/// The blend of the column refused; [`InsertError::Crease`], or [`InsertError::KeptEdge`] where the
/// feet are kept, where a step does not finish; the other picks' own refusal.
#[expect(clippy::too_many_lines, reason = "one construction, step by step")]
pub(crate) fn build(
    body: &Brep,
    asks: &[BlendAsk],
    low: &LowTop,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    rest: impl Fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let failed = |cause| {
        if low.kept {
            InsertError::KeptEdge { chain: 0, cause }
        } else {
            InsertError::Crease { chain: 0, cause }
        }
    };
    let none = || failed(CreaseError::NoRound);
    let make = |e: scx_make::MakeError| failed(CreaseError::Make(e));
    let cut = |e: scx_boolean::BooleanError| failed(CreaseError::Boolean(e));
    let res = cx.doc.resolution();
    let tol = body.resolution().approx().mm();
    let mm = Length::from_mm;
    let deepest = low
        .tops
        .iter()
        .map(|t| t.2)
        .chain(low.uprights.iter().map(|u| u.size))
        .fold(low.height, f64::max);
    // walls long enough to hold every rail
    let long = 4.0 * deepest;
    let region = |segments: Vec<Segment>| {
        Region::new(segments, Vec::new(), res).map_err(|e| make(scx_make::MakeError::from(e)))
    };
    let prism = |segments: Vec<Segment>, depth: f64, cx: &mut Cx<'_>| {
        let span = Span::new(mm(-depth), mm(0.0));
        extrude(&region(segments)?, &low.frame, span, cx).map_err(make)
    };
    let (outline, middles) = low.moved(tol).ok_or_else(none)?;
    let column = prism(outline, long, cx)?.body;
    let slab = low.sides.iter().map(|s| s.segment(s.start, s.end));
    let slab = prism(slab.collect(), low.height, cx)?.body;

    // the picks on the column, each ask in its place; a kept upright is not one of them
    let n: Vec3 = low.frame.z().into();
    let mut on: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut theirs: Vec<Vec<EdgeId>> = vec![Vec::new(); asks.len()];
    let tops = low.tops.iter().filter_map(|&(k, ask, _)| {
        let (m, s) = (middles.get(k)?, low.sides.get(k)?);
        Some((ask, low.lift(*m), s.edge))
    });
    let uprights = low.uprights.iter().filter(|_| !low.kept).filter_map(|u| {
        let s = low.sides.get(u.at)?;
        Some((u.ask, low.lift(s.start) - n * (long / 2.0), u.edge))
    });
    for (ask, at, of) in tops.chain(uprights) {
        let e = edge_at(&column, at, tol).ok_or_else(none)?;
        on.insert(e, of);
        theirs.get_mut(ask).ok_or_else(none)?.push(e);
    }
    let (places, picks): (Vec<usize>, Vec<BlendAsk>) = asks
        .iter()
        .zip(theirs)
        .enumerate()
        .filter(|(_, (_, edges))| !edges.is_empty())
        .map(|(i, (a, edges))| (i, BlendAsk { edges, ..a.clone() }))
        .unzip();
    let rolled = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..opts.clone()
    };
    let first = rest(&column, &picks, &rolled, cx).map_err(|e| on_part(e, &on, low))?;

    // what the blend took off the column, no deeper than the walls
    let own: BTreeMap<FaceId, Stands> = first
        .corners
        .iter()
        .enumerate()
        .flat_map(|(k, c)| c.faces.iter().map(move |f| (*f, Stands::Corner(k))))
        .chain(
            (0..)
                .zip(&first.made)
                .map(|(k, m)| (m.face, Stands::Blend(k))),
        )
        .collect();
    let mut tool = boolean(&slab, &first.done.body, BooleanOp::Subtract, cx).map_err(cut)?;
    let mut work = first.done.report.work + tool.report.work;
    let mut stands = stood(&tool, &BTreeMap::new(), &own);
    if low.kept {
        // in each round upright's wedge the turned ball's region in place of the mitre's
        for (j, u) in low.uprights.iter().enumerate() {
            let turned = low.turned(u).ok_or_else(none)?;
            let wedge = prism(turned.wedge, low.height, cx)?.body;
            let ball = revolve(&region(turned.section)?, &turned.frame, Turn::Full, cx);
            let ball = ball.map_err(make)?;
            let arc = ball.faces.walls.first().and_then(|w| w.get(2));
            let round: BTreeMap<FaceId, Stands> = arc
                .ok_or_else(none)?
                .faces()
                .into_iter()
                .map(|f| (f, Stands::Turn(j)))
                .collect();
            let beside = boolean(&tool.body, &wedge, BooleanOp::Subtract, cx).map_err(cut)?;
            let within = boolean(&wedge, &ball.body, BooleanOp::Subtract, cx).map_err(cut)?;
            let sides = stood(&beside, &stands, &BTreeMap::new());
            let turn = stood(&within, &BTreeMap::new(), &round);
            tool = boolean(&beside.body, &within.body, BooleanOp::Union, cx).map_err(cut)?;
            work += beside.report.work + within.report.work + tool.report.work;
            stands = stood(&tool, &sides, &turn);
        }
    }
    let left = boolean(body, &tool.body, BooleanOp::Subtract, cx).map_err(cut)?;
    work += left.report.work;
    if solids(&left.body) != solids(body) {
        let edge = low.edges().into_iter().next().ok_or_else(none)?;
        return Err(InsertError::Unrolled {
            overflow: low.off().ok_or_else(none)?,
            why: RollWhy::Loose { edge },
        });
    }
    let made = stood(&left, &BTreeMap::new(), &stands);
    let of = |s: Stands| -> Vec<FaceId> {
        made.iter()
            .filter(|(_, x)| **x == s)
            .map(|(f, _)| *f)
            .collect()
    };
    let mut faces = Vec::new();
    for (k, m) in first.made.iter().enumerate() {
        let edge = *on.get(&m.edge).ok_or_else(none)?;
        for face in of(Stands::Blend(k)) {
            faces.push(MadeFace {
                face,
                edge,
                chain: m.chain,
                ask: places.get(m.ask).copied().ok_or_else(none)?,
                blend: low.definition(body, edge, &m.blend).ok_or_else(none)?,
            });
        }
    }
    if faces.is_empty() {
        return Err(none());
    }
    // each corner of the column, by the corner of the top it stands for
    let mut corners: Vec<MadeCorner> = Vec::new();
    let mut at = Vec::new();
    for (k, c) in first.corners.iter().enumerate() {
        let far = |s: &&Side| (low.lift(s.start) - c.at).length();
        let near = low.sides.iter().min_by(|a, b| far(a).total_cmp(&far(b)));
        let vertex = near.ok_or_else(none)?.from;
        at.push(vertex);
        let turns = |u: &Upright| low.sides.get(u.at).is_some_and(|s| s.from == vertex);
        if !(low.kept && low.uprights.iter().any(turns)) {
            corners.extend(MadeCorner::new(
                body,
                vertex,
                c.shape,
                of(Stands::Corner(k)),
            ));
        }
    }
    if low.kept {
        for (j, u) in low.uprights.iter().enumerate() {
            let vertex = low.sides.get(u.at).ok_or_else(none)?.from;
            let turn = of(Stands::Turn(j));
            corners.extend(MadeCorner::new(
                body,
                vertex,
                CornerShape::RollingBall,
                turn,
            ));
        }
    }
    let mut changes = operand_origins(left.changes, |e| {
        let Entity::Face(f) = e else {
            return vec![Origin::Free];
        };
        let from = match stands.get(&f) {
            Some(Stands::Blend(k)) => first
                .made
                .get(*k)
                .and_then(|m| on.get(&m.edge))
                .map(|e| Origin::Edge(*e)),
            Some(Stands::Corner(k)) => at.get(*k).map(|v| Origin::Vertex(*v)),
            Some(Stands::Turn(j)) => low.uprights.get(*j).map(|u| Origin::Edge(u.edge)),
            None => None,
        };
        vec![from.unwrap_or(Origin::Free)]
    });
    let mut said = left.report.warnings;
    let mut out = left.body;

    // the picks elsewhere, each still under its own ask
    let mine = low.edges();
    let (places, others): (Vec<usize>, Vec<BlendAsk>) = asks
        .iter()
        .enumerate()
        .filter_map(|(i, a)| {
            let edges: Vec<EdgeId> = a
                .edges
                .iter()
                .copied()
                .filter(|e| !mine.contains(e))
                .collect();
            (!edges.is_empty()).then(|| (i, BlendAsk { edges, ..a.clone() }))
        })
        .unzip();
    if !others.is_empty() {
        let next =
            rest(&out, &others, opts, cx).map_err(|e| crate::insert::asks_as_given(e, &places))?;
        work += next.done.report.work;
        said = carried(&said, None, &next.done.changes, &next.done.body);
        said.extend(next.done.report.warnings);
        carry_made(
            &mut faces,
            &mut corners,
            &next.done.changes,
            &next.done.body,
        );
        let chains = faces.iter().map(|m| m.chain + 1).max().unwrap_or(0);
        for mut m in next.made {
            m.ask = places.get(m.ask).copied().unwrap_or(m.ask);
            m.chain += chains;
            faces.push(m);
        }
        corners = crate::made_corner::joined(
            corners,
            next.corners,
            &changes,
            &next.done.changes,
            &next.done.body,
        );
        changes = changes.then(next.done.changes, &next.done.body, |o| o);
        out = next.done.body;
    }
    let mut report = reported(&out, work);
    said.append(&mut report.warnings);
    report.warnings = marked(said, &out);
    report.warnings.dedup();
    Ok(Blended::new(
        Done::new(out, changes, report),
        faces,
        corners,
    ))
}

impl LowTop {
    /// The widest top blend off its wall: what a refusal of this route says is overflown.
    fn off(&self) -> Option<Box<Overflow>> {
        let widest = self.tops.iter().max_by(|a, b| a.2.total_cmp(&b.2))?;
        let side = self.sides.get(widest.0)?;
        Some(Box::new(Overflow::Off {
            chain: 0,
            edge: side.edge,
            face: side.wall,
        }))
    }

    /// The definition on the part of the blend of `edge` the column has as `on`: a kept round's ball
    /// rests on the top and touches the foot.
    fn definition(&self, body: &Brep, edge: EdgeId, on: &MadeBlend) -> Option<MadeBlend> {
        let Some(&rim) = self.feet.get(&edge) else {
            return Some(on.clone());
        };
        let blend = on.rolled()?;
        let n: Vec3 = self.frame.z().into();
        let top = blend.supports().iter().find(|s| {
            matches!(s.surface(), Surface::Plane(p)
                if Vec3::from(p.frame().z()).cross(n).length() <= DIR_TOL)
        })?;
        let curve = |e: EdgeId| match body.edge(e)?.shape() {
            EdgeShape::Curve { curve, .. } => Some(curve.clone()),
            EdgeShape::Collapsed => None,
        };
        Some(MadeBlend::OnEdge(EdgeRoll {
            support: top.clone(),
            rim,
            rim_curve: curve(rim)?,
            spine: curve(edge)?,
            size: blend.size().clone(),
            section: blend.section(),
            round: on.exact(),
        }))
    }
}

/// The faces of `done` that came of the face `f` of its second operand.
fn from_tool<K>(done: &Done<K>, f: FaceId) -> Vec<FaceId> {
    let from = Origin::Operand(Operand::from_raw(1), Entity::Face(f));
    done.changes
        .faces
        .created
        .iter()
        .filter(|(g, os)| done.body.face(*g).is_some() && os.contains(from))
        .map(|(g, _)| *g)
        .collect()
}

/// The refusal `e` of the column's blend, named on the part: its size where it names one, a stop as
/// it is, any other as a corner not built, its entities being the column's.
fn on_part(e: InsertError, on: &BTreeMap<EdgeId, EdgeId>, low: &LowTop) -> InsertError {
    use scx_num::error::ErrorKind;
    if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) {
        return e;
    }
    if let InsertError::TooLarge { edge, fits, .. } = e
        && let Some(edge) = on.get(&edge)
    {
        return InsertError::too_large(*edge, fits);
    }
    let vertex = low
        .uprights
        .first()
        .and_then(|u| low.sides.get(u.at))
        .or_else(|| low.tops.first().and_then(|t| low.sides.get(t.0)))
        .map(|s| s.from);
    match (vertex, low.off()) {
        (Some(vertex), Some(overflow)) => InsertError::Unrolled {
            overflow,
            why: RollWhy::Corner { vertex },
        },
        _ => e,
    }
}
