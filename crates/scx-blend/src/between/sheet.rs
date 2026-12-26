// Written for solidcorex. Apache-2.0.
//! The filling between two walls where at least one is a cone, as a closed body: the rounds, the
//! two walls between them, and the planes it ends on.
//!
//! A round is the rolling ball's [`Blend`] along its centre's path ([`super::track`]), fitted as
//! the blend's certified net. Its edges are known beforehand and nothing is searched for: a rail
//! is a row of the net, and the curve on an end plane is the place on each section's arc that
//! stands at the plane's height, in closed form. Each edge states the proved distance of its
//! curve from the faces it lies on.

use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{
    Blend, NetError, NetFit, Section, Side, Size, SpanBound, SpanProof, Support,
};
use scx_surface::{
    BlendSurface, Cone, Definition, PcurveAim, PcurveFit, Plane, Procedural, Surface, fit_pcurve,
};

use super::track::{Run, Track};
use super::wall::Seat;
use super::{BetweenError, one};
use crate::insert::use_bound;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, fronted_region};

/// The degree the paths and the curves on the end planes are fitted at.
const DEGREE: usize = 5;

/// The spans a fit starts with, and the most it is refined to.
const SPANS: [usize; 2] = [8, 1024];

/// The share of the resolution the fits of closed forms are held to: the bounds of the faces
/// they lie on are the resolution's own order, and theirs is not to add to them.
const FINE: f64 = 1e-2;

/// How far past its last section a round's net runs, as a share of the run: its edges on the end
/// planes then lie inside the net.
const PAST: f64 = 0.02;

/// Two knots of a path nearer than this share of its run are one, as those of walls with one lean
/// are but for their rounding. A net's error grows with the square of the way from a knot, so
/// this near it is that of the knot, and a span so short would be all rounding.
const BESIDE: f64 = 1e-6;

/// The rounds of a gap.
#[derive(Debug, Clone, Copy)]
pub(super) enum Rounds {
    /// One round, over the saddle. Whether each side's wall ends at the upper plane before its
    /// rail turns down again.
    One { track: Track, cut: [bool; 2] },
    /// One in front and one behind.
    Two([Track; 2]),
}

impl Rounds {
    /// The track and the run of the round in front (`half` 0) or behind (1).
    fn of(&self, half: usize) -> (Track, Run) {
        match self {
            Self::One { track, .. } => (*track, Run::Over),
            Self::Two([front, behind]) => (
                if half == 0 { *front } else { *behind },
                Run::Half { behind: half == 1 },
            ),
        }
    }

    /// The parameter, along the run of `half`, at which its rail on side `i` stands at `z`.
    fn rail_at(&self, half: usize, i: usize, z: f64) -> Option<f64> {
        let (track, run) = self.of(half);
        let p = track.at_level(run, *one(&END, i), z)?;
        Some(if run == Run::Over && half == 1 { -p } else { p })
    }

    /// The parameters, along the run of the net of `half`, of the filling's corners on it.
    fn corners(&self, half: usize, [low, high]: [f64; 2]) -> Option<Vec<f64>> {
        let halves: &[usize] = match self {
            Self::One { .. } => &[0, 1],
            Self::Two(_) => &[half],
        };
        let mut out = Vec::with_capacity(8);
        for &half in halves {
            for i in 0..2 {
                out.push(self.rail_at(half, i, low)?);
                if self.cut(i) {
                    out.push(self.rail_at(half, i, high)?);
                }
            }
        }
        Some(out)
    }

    /// The point at the height `z` of the arc at `s` in front or behind.
    fn level_point(&self, half: usize, s: f64, z: f64) -> Option<Vec3> {
        let (track, run) = self.of(half);
        let p = track.level_point(run, s, z)?;
        let mirrored = run == Run::Over && half == 1;
        Some(if mirrored {
            Vec3::new(p.x, -p.y, p.z)
        } else {
            p
        })
    }

    /// Whether the filling ends on the upper plane at side `i`.
    pub(super) fn cut(&self, i: usize) -> bool {
        match self {
            Self::One { cut, .. } => *one(cut, i),
            Self::Two(_) => true,
        }
    }
}

/// Where the contacts with A and with B are on a section's arc.
const END: [f64; 2] = [1.0, -1.0];

/// The filling as a body of its own.
pub(super) struct Filling {
    pub(super) body: Brep,
    /// Its faces on the lower plane, and on the upper one.
    pub(super) start: FaceId,
    pub(super) ends: Vec<FaceId>,
    /// Its faces on the walls of A and B.
    pub(super) walls: [FaceId; 2],
    /// Its rounds, in front before behind, each with its definition.
    pub(super) rounds: Vec<(FaceId, Blend)>,
}

/// What a filling is made in.
pub(super) struct Shop<'a> {
    pub(super) seat: &'a Seat,
    /// The two walls' surfaces, each with its normal away from its axis and its seam away from
    /// the gap: the body's own but for the seam, so that the union reads them as the same.
    pub(super) walls: &'a [Surface; 2],
    pub(super) doc: Document,
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

/// A round's net as a surface, and what its edges need of it.
struct Sheet {
    surface: Surface,
    blend: Blend,
    /// The net's bound: how far it is from the round's definition.
    bound: f64,
    /// The rails on A and on B, by the run's parameter, and the net's `v` they are at.
    rails: [(Curve, f64); 2],
    /// Whether the surface's front faces the ball.
    front: Sense,
}

/// The parts of the body, as they are added.
#[derive(Default)]
struct Parts {
    points: Vec<Point3>,
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    fronts: Vec<Sense>,
}

impl Parts {
    fn point(&mut self, p: Point3) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    fn edge(&mut self, curve: Curve, over: Extent1d, ends: [usize; 2]) -> usize {
        self.edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy: None,
        });
        self.edges.len() - 1
    }

    /// `edges` as one loop, each run on from the end of the one before; their pcurves are added
    /// after.
    fn ring(&self, edges: &[usize]) -> Option<Vec<(usize, Sense)>> {
        let (&first, rest) = edges.split_first()?;
        let mut left = rest.to_vec();
        let mut out = vec![(first, Sense::Forward)];
        let [start, mut at] = self.edges.get(first)?.ends;
        while !left.is_empty() {
            let (k, sense, to) = left.iter().enumerate().find_map(|(k, &e)| {
                let [a, b] = self.edges.get(e)?.ends;
                if a == at {
                    Some((k, Sense::Forward, b))
                } else if b == at {
                    Some((k, Sense::Reversed, a))
                } else {
                    None
                }
            })?;
            out.push((left.remove(k), sense));
            at = to;
        }
        (at == start).then_some(out)
    }
}

/// The filling of `rounds` between the heights `levels`.
pub(super) fn filling(
    shop: &mut Shop<'_>,
    rounds: &Rounds,
    levels: [f64; 2],
) -> Result<Filling, BetweenError> {
    let mut parts = Parts::default();
    let lost = || BetweenError::Definition;
    let halves: &[usize] = match rounds {
        Rounds::One { .. } => &[0],
        Rounds::Two(_) => &[0, 1],
    };
    let mut sheets = Vec::with_capacity(halves.len());
    for &half in halves {
        sheets.push(sheet(shop, rounds, half, levels)?);
    }
    let sheet_of = |half: usize| sheets.get(half).or_else(|| sheets.first());
    // the corners, by level, half and side
    let mut corners = [[[None; 2]; 2]; 2];
    for (l, (z, halves)) in levels.into_iter().zip(&mut corners).enumerate() {
        for (half, sides) in halves.iter_mut().enumerate() {
            for (i, (s, corner)) in END.into_iter().zip(sides).enumerate() {
                if l == 0 || rounds.cut(i) {
                    let at = rounds.level_point(half, s, z).ok_or_else(lost)?;
                    *corner = Some(parts.point(shop.at(at)));
                }
            }
        }
    }
    let corner =
        |l: usize, half: usize, i: usize| one(one(one(&corners, l), half), i).ok_or_else(lost);
    // the rails, side by side: `(edge, half)`
    let mut rails: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
    for (i, out) in rails.iter_mut().enumerate() {
        let mut add = |half: usize, from: (f64, usize), to: (f64, usize)| {
            let (curve, _) = one(&sheet_of(half).ok_or_else(lost)?.rails, i);
            let over = Extent1d::new(from.0, to.0).ok_or_else(lost)?;
            let edge = parts.edge(curve.clone(), over, [from.1, to.1]);
            out.push((edge, half));
            Ok::<(), BetweenError>(())
        };
        let at = |half: usize, l: usize| -> Result<(f64, usize), BetweenError> {
            let p = rounds.rail_at(half, i, *one(&levels, l)).ok_or_else(lost)?;
            Ok((p, corner(l, half, i)?))
        };
        match rounds {
            Rounds::One { .. } if !rounds.cut(i) => add(0, at(1, 0)?, at(0, 0)?)?,
            Rounds::One { .. } => {
                add(0, at(1, 0)?, at(1, 1)?)?;
                add(0, at(0, 1)?, at(0, 0)?)?;
            }
            Rounds::Two(_) => {
                add(0, at(0, 0)?, at(0, 1)?)?;
                add(1, at(1, 0)?, at(1, 1)?)?;
            }
        }
    }
    // the walls' circles at both levels
    let mut arcs = [[None; 2]; 2];
    for (l, (z, sides)) in levels.into_iter().zip(&mut arcs).enumerate() {
        for (i, (s, arc)) in END.into_iter().zip(sides).enumerate() {
            if l == 0 || rounds.cut(i) {
                let feet = [0, 1].map(|half| rounds.level_point(half, s, z));
                let [Some(front), Some(behind)] = feet else {
                    return Err(lost());
                };
                let (curve, over) =
                    circle(shop, rounds, (i, z), [front, behind]).ok_or_else(lost)?;
                // counter-clockwise about the axes, A's runs from behind to in front
                let [from, to] = if i == 0 { [1, 0] } else { [0, 1] };
                let ends = [corner(l, from, i)?, corner(l, to, i)?];
                *arc = Some(parts.edge(curve, over, ends));
            }
        }
    }
    let arc = |l: usize, i: usize| one(one(&arcs, l), i).ok_or_else(lost);
    // the rounds' curves on the planes: `(edge, half)`
    let mut low = Vec::with_capacity(2);
    let mut high = Vec::with_capacity(2);
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(lost)?;
    for half in 0..2 {
        for (l, (z, out)) in levels.into_iter().zip([&mut low, &mut high]).enumerate() {
            if l == 1 && matches!(rounds, Rounds::One { .. }) {
                continue;
            }
            let across = |t: f64| {
                let p = rounds.level_point(half, 1.0 - 2.0 * t, z)?;
                Some(shop.at(p))
            };
            let [Some(a), Some(b)] = [0, 1].map(|i| along_wall(shop, rounds, (half, i), z)) else {
                return Err(lost());
            };
            let curve = through(&across, unit, shop.fine(), [a, b])?;
            let ends = [corner(l, half, 0)?, corner(l, half, 1)?];
            out.push((parts.edge(curve, unit, ends), half));
        }
    }
    if let Rounds::One { track, .. } = rounds {
        // each from behind to in front, along the wall it keeps to
        let [_, z] = levels;
        for i in (0..2).filter(|&i| rounds.cut(i)) {
            let end = rounds.rail_at(0, i, z).ok_or_else(lost)?;
            let over = Extent1d::new(-end, end).ok_or_else(lost)?;
            let along = |p: f64| {
                let s = if p.abs() >= end {
                    *one(&END, i)
                } else {
                    track.arc_at_level(p, i, z)?
                };
                Some(shop.at(track.station(Run::Over, p)?.on_arc(s)))
            };
            let [Some(a), Some(b)] = [1, 0].map(|half| along_wall(shop, rounds, (half, i), z))
            else {
                return Err(lost());
            };
            let curve = through(&along, over, shop.fine(), [a, b])?;
            let ends = [corner(1, 1, i)?, corner(1, 0, i)?];
            high.push((parts.edge(curve, over, ends), i));
        }
    }
    let only = |v: &[(usize, usize)], k: usize| -> Vec<usize> {
        v.iter().filter(|e| e.1 == k).map(|e| e.0).collect()
    };
    let all = |v: &[(usize, usize)]| -> Vec<usize> { v.iter().map(|e| e.0).collect() };
    // the rounds
    for (half, sheet) in sheets.iter().enumerate() {
        let one = matches!(rounds, Rounds::One { .. });
        let pick = |v: &[(usize, usize)]| if one { all(v) } else { only(v, half) };
        let [rail_a, rail_b] = &rails;
        let edges = [pick(&low), pick(rail_a), pick(&high), pick(rail_b)].concat();
        let on_rail = |e: usize| {
            let mut sides = rails.iter().zip(&sheet.rails);
            sides.find(|(r, _)| r.iter().any(|r| r.0 == e))
        };
        let ring = parts.ring(&edges).ok_or_else(lost)?;
        let mut uses = Vec::with_capacity(ring.len());
        for (edge, sense) in ring {
            let (pcurve, bound) = match on_rail(edge) {
                Some((_, (_, v))) => (row(*v).ok_or_else(lost)?, sheet.bound),
                None => shop.pcurve(&parts, edge, &sheet.surface)?,
            };
            uses.push(parts.lies(edge, sense, pcurve, bound)?);
        }
        parts.faces.push(RegionFace {
            surface: sheet.surface.clone(),
            uses,
        });
        parts.fronts.push(sheet.front);
    }
    // the walls: the filling is outside them
    for (i, (surface, rails)) in shop.walls.iter().zip(&rails).enumerate() {
        let mut edges = vec![arc(0, i)?];
        edges.extend(all(rails));
        if rounds.cut(i) {
            edges.push(arc(1, i)?);
        }
        let ring = parts.ring(&edges).ok_or_else(lost)?;
        let mut uses = Vec::with_capacity(ring.len());
        for (edge, sense) in ring {
            let on_rail = rails.iter().any(|r| r.0 == edge);
            uses.push(if on_rail {
                let (pcurve, bound) = shop.pcurve(&parts, edge, surface)?;
                parts.lies(edge, sense, pcurve, bound)?
            } else {
                RegionUse {
                    edge,
                    sense,
                    pcurve: None,
                    bound: None,
                }
            });
        }
        parts.faces.push(RegionFace {
            surface: surface.clone(),
            uses,
        });
        parts.fronts.push(Sense::Reversed);
    }
    // the planes, each facing out of the filling
    let mut flats = vec![(0, [vec![arc(0, 0)?, arc(0, 1)?], all(&low)].concat())];
    match rounds {
        Rounds::One { .. } => {
            for i in (0..2).filter(|&i| rounds.cut(i)) {
                flats.push((1, [vec![arc(1, i)?], only(&high, i)].concat()));
            }
        }
        Rounds::Two(_) => {
            flats.push((1, [vec![arc(1, 0)?, arc(1, 1)?], all(&high)].concat()));
        }
    }
    for (l, edges) in &flats {
        let z = if *l == 0 { -shop.seat.z } else { shop.seat.z };
        let origin = shop.at(Vec3::new(0.0, 0.0, *one(&levels, *l)));
        let frame = Frame::new(origin, z, shop.seat.x).ok_or_else(lost)?;
        let uses = parts.ring(edges).ok_or_else(lost)?;
        parts.faces.push(RegionFace {
            surface: Surface::Plane(Plane::new(frame)),
            uses: uses
                .into_iter()
                .map(|(edge, sense)| RegionUse {
                    edge,
                    sense,
                    pcurve: None,
                    bound: None,
                })
                .collect(),
        });
        parts.fronts.push(Sense::Forward);
    }
    let made = rounds.count();
    let (body, ids) = fronted_region(
        &parts.points,
        parts.edges,
        parts.faces,
        &parts.fronts,
        shop.doc,
    )
    .map_err(|e| BetweenError::Filling(Box::new(e)))?;
    let id = |k: usize| ids.get(k).copied().ok_or_else(lost);
    Ok(Filling {
        body,
        start: id(made + 2)?,
        ends: ids.iter().skip(made + 3).copied().collect(),
        walls: [id(made)?, id(made + 1)?],
        rounds: ids
            .iter()
            .copied()
            .zip(sheets.into_iter().map(|s| s.blend))
            .collect(),
    })
}

impl Rounds {
    /// How many rounds there are.
    fn count(&self) -> usize {
        match self {
            Self::One { .. } => 1,
            Self::Two(_) => 2,
        }
    }
}

impl Parts {
    /// A use of `edge` within `bound` of its surface, which the edge states too.
    fn lies(
        &mut self,
        edge: usize,
        sense: Sense,
        pcurve: Curve2,
        bound: f64,
    ) -> Result<RegionUse, BetweenError> {
        let lost = || BetweenError::Definition;
        let e = self.edges.get_mut(edge).ok_or_else(lost)?;
        let before = e.accuracy.as_ref().map_or(0.0, |r| r.acc.length().mm());
        if bound > before {
            e.accuracy = Some(on_surfaces(bound).ok_or_else(lost)?);
        }
        Ok(RegionUse {
            edge,
            sense,
            pcurve: Some(pcurve),
            bound: use_bound(Some(bound)).map_err(|_| lost())?,
        })
    }
}

/// An edge's record: its curve is proved within `bound` of the surfaces it lies on.
fn on_surfaces(bound: f64) -> Option<Arc<Recorded>> {
    let bound = Length::from_mm(round_up(bound));
    Some(Arc::new(Recorded {
        acc: Accuracy::new(bound)?,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Bernstein,
            reads: Reads::NONE,
        }),
    }))
}

impl Shop<'_> {
    /// The point at `p` of the seat's coordinates.
    fn at(&self, p: Vec3) -> Point3 {
        self.seat.at(Point2::new(p.x, p.y), p.z)
    }

    /// How near the fits of closed forms are held.
    fn fine(&self) -> f64 {
        self.doc.resolution().zone().mm() * FINE
    }

    /// The pcurve of `edge` on `surface` and its proved distance.
    fn pcurve(
        &mut self,
        parts: &Parts,
        edge: usize,
        surface: &Surface,
    ) -> Result<(Curve2, f64), BetweenError> {
        let e = parts.edges.get(edge).ok_or(BetweenError::Definition)?;
        let res = self.doc.resolution();
        let aim = PcurveAim::within(res.approx().mm());
        match fit_pcurve(&e.curve, surface, e.over, aim, res, self.budget, self.stop) {
            Ok(PcurveFit::Exact(c)) => Ok((c, 0.0)),
            Ok(PcurveFit::Fitted(f)) => Ok((f.curve(), f.bound)),
            Err(e) => {
                self.stop.check()?;
                self.spent()?;
                Err(BetweenError::Edge(Box::new(e)))
            }
        }
    }

    /// Whether the budget is spent.
    fn spent(&self) -> Result<(), BetweenError> {
        if self.budget.used() >= self.budget.limit() {
            return Err(BetweenError::Exhausted(Exhausted {
                limit: self.budget.limit(),
            }));
        }
        Ok(())
    }
}

/// The line across the net's `u` at `v`.
fn row(v: f64) -> Option<Curve2> {
    Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))
        .ok()
        .map(Curve2::Line)
}

/// Where `p` lies on a cylinder or cone, its `u` within the first turn.
fn on_wall(surface: &Surface, p: Point3) -> Option<[f64; 2]> {
    // `u` is a parameter of the turn's four arcs, up to a part in 400 of a turn off the angle
    let (frame, arcs) = match surface {
        Surface::Cylinder(c) => (c.frame(), c.arcs()),
        Surface::Cone(c) => (c.frame(), Cone::arcs()),
        _ => return None,
    };
    let d = p - frame.origin();
    let u = arcs.of_direction(d.dot(frame.x().into()), d.dot(frame.y().into()));
    Some([u, d.dot(frame.z().into())])
}

/// The circle of side `i`'s wall at the height `z`, and the part of it between the contacts in
/// front and behind that faces the other wall, counter-clockwise.
fn circle(
    shop: &Shop<'_>,
    rounds: &Rounds,
    (i, z): (usize, f64),
    [front, behind]: [Vec3; 2],
) -> Option<(Curve, Extent1d)> {
    let (track, _) = rounds.of(0);
    let flank = track.flanks.get(i)?;
    let (x, sign) = if i == 0 {
        (0.0, -1.0)
    } else {
        (track.apart, 1.0)
    };
    let frame = Frame::new(
        shop.at(Vec3::new(x, 0.0, z)),
        shop.seat.z,
        shop.seat.x * sign,
    )?;
    let circle = Circle::new(frame, Length::from_mm(flank.at(z)), Sense::Forward).ok()?;
    // the gap is half a turn from the frame's x
    let turn = |p: Vec3| {
        let t = fmath::atan2(p.y * sign, (p.x - x) * sign);
        if t < 0.0 {
            t + core::f64::consts::TAU
        } else {
            t
        }
    };
    let (from, to) = if i == 0 {
        (behind, front)
    } else {
        (front, behind)
    };
    Some((Curve::Circle(circle), Extent1d::new(turn(from), turn(to))?))
}

/// The direction along the circle of side `i`'s wall at the height `z`, where the round of
/// `half` leaves it: the round touches the wall, so its own curve at that height starts so.
fn along_wall(shop: &Shop<'_>, rounds: &Rounds, (half, i): (usize, usize), z: f64) -> Option<Vec3> {
    let foot = rounds.level_point(half, *one(&END, i), z)?;
    let apart = rounds.of(half).0.apart;
    let out = Vec2::new(foot.x - if i == 0 { 0.0 } else { apart }, foot.y).normalized()?;
    Some(shop.seat.y * out.x - shop.seat.x * out.y)
}

/// The curve through `f` over `over`, along the lines `ends` at its ends, refined until it is
/// within `aim` of `f` between the places it is fitted at.
///
/// Its ends are where it touches a circle of a wall. Off by an angle `a` there, it would cross
/// that circle a second time about `2 a` radii farther on, which a Boolean reads as a corner of
/// its own.
fn through(
    f: &dyn Fn(f64) -> Option<Point3>,
    over: Extent1d,
    aim: f64,
    ends: [Vec3; 2],
) -> Result<Curve, BetweenError> {
    let step = (over.max() - over.min()) / 1024.0;
    // the derivative from five places on the inside, kept to the line
    let slope = |at: f64, step: f64, line: Vec3| {
        let from = f(at)?;
        let mut d = 0.0;
        for (k, weight) in [48.0, -36.0, 16.0, -3.0].iter().enumerate() {
            d += weight * (f(at + step * (k as f64 + 1.0))? - from).dot(line);
        }
        Some((line * (d / (12.0 * step))).to_array())
    };
    let slopes = slope(over.min(), step, ends[0]).zip(slope(over.max(), -step, ends[1]));
    let g = |t: f64| f(t).map(|p| p.to_vec().to_array());
    slopes
        .and_then(|(a, b)| fitted(&g, over, aim, Some([a, b])))
        .map(|c| Curve::Nurbs(Arc::new(c)))
        .ok_or(BetweenError::Definition)
}

/// The interpolant of `f` over `over`, with `ends` its derivatives there where they are known,
/// on twice as many spans until it is within `aim` of `f` at two places inside every span.
fn fitted<const N: usize>(
    f: &dyn Fn(f64) -> Option<[f64; N]>,
    over: Extent1d,
    aim: f64,
    ends: Option<[[f64; N]; 2]>,
) -> Option<NurbsCurve<N>> {
    let at = |k: f64, n: usize| {
        let t = k / n as f64;
        over.min() + (over.max() - over.min()) * t
    };
    let [first, most] = SPANS;
    let mut n = first;
    while n <= most {
        let mut ts: Vec<f64> = (0..=n).map(|k| at(k as f64, n)).collect();
        *ts.last_mut()? = over.max();
        let data: Vec<[f64; N]> = ts.iter().map(|&t| f(t)).collect::<Option<_>>()?;
        let [start, end] = match ends {
            Some([a, b]) => [End::Tangent { d1: a }, End::Tangent { d1: b }],
            None => [End::Point, End::Point],
        };
        let curve = interpolate(&data, &ts, DEGREE, &start, &end)
            .ok()?
            .into_curve()
            .ok()?;
        let near = (0..n).all(|k| {
            [0.3, 0.7].iter().all(|share| {
                let t = at(k as f64 + share, n);
                f(t).zip(curve.point(t, Approach::Above).ok())
                    .is_some_and(|(want, got)| {
                        let off = got.iter().zip(&want).map(|(a, b)| (a - b) * (a - b));
                        off.sum::<f64>().sqrt() <= aim
                    })
            })
        });
        if near {
            return Some(curve);
        }
        n *= 2;
    }
    None
}

/// The round of `half` as a surface: the ball's [`Blend`] along its path between the heights
/// `levels`, and its certified net.
fn sheet(
    shop: &mut Shop<'_>,
    rounds: &Rounds,
    half: usize,
    levels: [f64; 2],
) -> Result<Sheet, BetweenError> {
    let lost = || BetweenError::Definition;
    let (track, run) = rounds.of(half);
    let over = reach(rounds, half, levels).ok_or_else(lost)?;
    let stations = |p: f64| track.station(run, p);
    // the centre's path; it only leads, each section is solved square to it
    let seat = *shop.seat;
    let turned = |v: Vec3| (seat.x * v.x + seat.y * v.y + seat.z * v.z).to_array();
    let centre = |p: f64| {
        let c = stations(p)?.centre;
        Some(seat.at(Point2::new(c.x, c.y), c.z).to_vec().to_array())
    };
    let [first, last] = [over.min(), over.max()].map(|p| stations(p).map(|s| turned(s.along)));
    let ends = [first.ok_or_else(lost)?, last.ok_or_else(lost)?];
    let mut spine = fitted(&centre, over, shop.fine(), Some(ends)).ok_or_else(lost)?;
    // The net is the ball's own round at the knots of its path and within its bound between them.
    // Where it stands on a circle of a wall it touches that circle: off by `e` there, it would
    // meet the circle again about `sqrt(2 e r)` farther on, past the resolution for an `e` far
    // below it. So the path has a knot at each such place.
    let near = (over.max() - over.min()) * BESIDE;
    for p in rounds.corners(half, levels).ok_or_else(lost)? {
        let beside = |k: &f64| (k - p).abs() <= near;
        if !spine.knots().iter().any(beside) {
            spine = spine.insert_knot(p, 1).map_err(|_| lost())?;
        }
    }
    let mut supports = Vec::with_capacity(2);
    for (i, surface) in shop.walls.iter().enumerate() {
        let contact = |p: f64| on_wall(surface, shop.at(*one(&stations(p)?.feet, i)));
        // Newton starts a section's feet here and solves them, so the resolution will do. `u` has a
        // jump in its second derivative at each quarter turn, which a finer fit would only chase
        let aim = shop.doc.resolution().zone().mm();
        let rail = fitted(&contact, over, aim, None).ok_or_else(lost)?;
        let rail = Curve2::Nurbs(Arc::new(rail));
        supports.push(Support::new(Arc::new(surface.clone()), Side::Front, rail));
    }
    let supports: [Support; 2] = supports.try_into().map_err(|_| lost())?;
    let blend = Blend::new(
        supports,
        Curve::Nurbs(Arc::new(spine)),
        Size::Constant(Length::from_mm(track.size)),
        Section::Circle,
    )
    .map_err(|_| lost())?;
    let tol = shop.doc.resolution().net_goal().mm();
    if !blend
        .balls_fold(over, tol, [false; 2], shop.stop)?
        .is_clear()
    {
        return Err(lost());
    }
    let net = blend
        .to_nurbs(over, tol, NetFit::Exact, shop.budget, shop.stop)
        .map_err(|e| match e {
            NetError::Stopped => BetweenError::Stopped,
            e => BetweenError::Net(Box::new(e)),
        })?
        // its certificate asks for far shorter spans than the shape does
        .coarsened(0.0);
    let Some(bound) = net.bound() else {
        shop.spent()?;
        let open = |s: &&SpanBound| !matches!(s.proof(), SpanProof::Certified { .. });
        let along = net.spans().iter().find(open).map_or(over, SpanBound::along);
        return Err(BetweenError::Net(Box::new(NetError::NotProved {
            t: [along.min(), along.max()],
            bound: f64::INFINITY,
        })));
    };
    let grid = net.net();
    let vs = grid.domain().y_interval();
    let rows = [vs.min(), vs.max()].map(|v| {
        let c = grid.iso(ParamAxis::V, v).ok()?;
        Some((Curve::Nurbs(Arc::new(c)), v))
    });
    let [Some(low), Some(high)] = rows else {
        return Err(lost());
    };
    let mid = over.mid();
    let station = stations(mid).ok_or_else(lost)?;
    let foot = shop.at(station.feet[0]);
    let rails = if (low.0.point(mid) - foot).length() <= (high.0.point(mid) - foot).length() {
        [low, high]
    } else {
        [high, low]
    };
    let surface = Procedural::new(Definition::Blend(BlendSurface::from(net)))
        .map(|p| Surface::Procedural(Arc::new(p)))
        .map_err(|_| lost())?;
    let at = Point2::new(mid, vs.mid());
    let n = surface.normal(at, [Approach::Above; 2]).ok_or_else(lost)?;
    let towards = shop.at(station.centre) - surface.point(at);
    let front = if Vec3::from(n).dot(towards) > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Ok(Sheet {
        surface,
        blend,
        bound,
        rails,
        front,
    })
}

/// The run the round of `half` is needed over between the heights `levels`, and a little past.
fn reach(rounds: &Rounds, half: usize, [low, high]: [f64; 2]) -> Option<Extent1d> {
    /// How many arcs the farthest section is sought on.
    const READ: usize = 32;
    let (track, run) = rounds.of(half);
    let at = |z: f64| -> Option<Vec<f64>> {
        (0..=READ)
            .map(|k| track.at_level(run, 1.0 - 2.0 * k as f64 / READ as f64, z))
            .collect()
    };
    let lowest = at(low)?;
    let (lo, hi) = match run {
        Run::Over => {
            let far = lowest.into_iter().fold(0.0, f64::max);
            (-far, far)
        }
        Run::Half { .. } => (
            lowest.into_iter().fold(f64::INFINITY, f64::min),
            at(high)?.into_iter().fold(f64::NEG_INFINITY, f64::max),
        ),
    };
    let past = PAST * (hi - lo);
    let room = 0.5 * (track.saddle() - hi);
    match run {
        Run::Over => Extent1d::new(lo - past, hi + past),
        Run::Half { .. } => Extent1d::new(lo - past, hi + past.min(room)),
    }
}
