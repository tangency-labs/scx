// Written for solidcorex. Apache-2.0.
//! The filling where the walls taper or the ball varies, as a closed body: the rounds, the
//! two walls between them, and the planes it ends on.
//!
//! A round is the rolling ball's [`Blend`] along its centre's path ([`super::track`]), fitted as
//! the blend's certified net. Its edges are known beforehand and nothing is searched for: a rail
//! is a row of the net, and the curve on an end plane is the place on each section's arc that
//! stands at the plane's height, in closed form. Each edge states the proved distance of its
//! curve from the faces it lies on.

use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{
    Blend, NetError, NetFit, Section, Side, Size, SpanBound, SpanProof, Support,
};
use scx_surface::{
    Aim, BlendSurface, Cone, Definition, PcurveAim, PcurveFit, Plane, Procedural, Surface,
    fit_pcurve, pcurve_edge_gap,
};

use super::crest::Crest;
use super::ridge::ridged;
use super::track::{Run, Track};
use super::wall::Seat;
use super::{BetweenError, one};
use crate::insert::use_bound;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, fronted_region};

/// The degree the paths and the curves on the end planes are fitted at.
pub(super) const DEGREE: usize = 5;

/// The spans a fit starts with, and the most it is refined to.
const SPANS: [usize; 2] = [8, 1024];

/// The share of the resolution the fits of closed forms are held to: the bounds of the faces
/// they lie on are the resolution's own order, and theirs is not to add to them.
const FINE: f64 = 1e-2;

/// How far past its last section a round's net runs, as a share of the run: its edges on the end
/// planes then lie inside the net.
pub(super) const PAST: f64 = 0.02;

/// Two knots of a path nearer than this share of its run are one, as those of walls with one lean
/// are but for their rounding. A net's error grows with the square of the way from a knot, so
/// this near it is that of the knot, and a span so short would be all rounding.
const BESIDE: f64 = 1e-6;

/// The rounds of a gap.
#[derive(Debug, Clone, Copy)]
pub(super) enum Rounds<'a> {
    /// One round, over the saddle. Whether each side's wall ends at the upper plane before its
    /// rail turns down again.
    One {
        track: Track<'static>,
        cut: [bool; 2],
    },
    /// One in front and one behind.
    Two([Track<'a>; 2]),
    /// One in front and one behind that meet in a ridge over the gap.
    Crest(Crest),
}

impl<'a> Rounds<'a> {
    /// The track and the run of the round in front (`half` 0) or behind (1).
    fn of(&self, half: usize) -> (Track<'a>, Run) {
        match self {
            Self::One { track, .. } => (*track, Run::Over),
            Self::Crest(c) => (c.track, Run::Over),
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
            Self::Two(_) | Self::Crest(_) => &[half],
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
    pub(super) fn level_point(&self, half: usize, s: f64, z: f64) -> Option<Vec3> {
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
            Self::Crest(c) => c.cut(i),
        }
    }
}

/// Where the contacts with A and with B are on a section's arc.
pub(super) const END: [f64; 2] = [1.0, -1.0];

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
    /// The two walls' surfaces, each with its normal out of the material and its seam away from
    /// the gap: the body's own but for the seam, so that the union reads them as the same.
    pub(super) walls: &'a [Surface; 2],
    pub(super) doc: Document,
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

/// A round's net as a surface, and what its edges need of it.
pub(super) struct Sheet {
    pub(super) surface: Surface,
    pub(super) blend: Blend,
    /// The net's bound: how far it is from the round's definition.
    pub(super) bound: f64,
    /// The rails on A and on B, by the run's parameter, and the net's `v` they are at.
    pub(super) rails: [(Curve, f64); 2],
    /// Whether the surface's front faces the ball.
    pub(super) front: Sense,
}

/// The parts of the body, as they are added.
#[derive(Default)]
pub(super) struct Parts {
    pub(super) points: Vec<Point3>,
    pub(super) edges: Vec<RegionEdge>,
    pub(super) faces: Vec<RegionFace>,
    pub(super) fronts: Vec<Sense>,
}

impl Parts {
    pub(super) fn point(&mut self, p: Point3) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    pub(super) fn edge(&mut self, curve: Curve, over: Extent1d, ends: [usize; 2]) -> usize {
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
    pub(super) fn ring(&self, edges: &[usize]) -> Option<Vec<(usize, Sense)>> {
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
    if let Rounds::Crest(crest) = rounds {
        return ridged(shop, crest, levels);
    }
    let mut parts = Parts::default();
    let lost = || BetweenError::Definition;
    let halves: &[usize] = match rounds {
        Rounds::One { .. } => &[0],
        _ => &[0, 1],
    };
    let mut sheets = Vec::with_capacity(halves.len());
    for &half in halves {
        let over = reach(rounds, half, levels).ok_or_else(lost)?;
        let corners = rounds.corners(half, levels).ok_or_else(lost)?;
        sheets.push(sheet(shop, rounds.of(half), over, &corners)?);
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
            _ => {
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
            let seat = shop.seat;
            let across = |t: f64| {
                let p = rounds.level_point(half, 1.0 - 2.0 * t, z)?;
                Some(seat.place(p))
            };
            let [Some(a), Some(b)] = [0, 1].map(|i| along_wall(shop, rounds, (half, i), z)) else {
                return Err(lost());
            };
            let curve = through(shop, &across, unit, [Some(a), Some(b)])?;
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
            let seat = shop.seat;
            let along = |p: f64| {
                let s = if p.abs() >= end {
                    *one(&END, i)
                } else {
                    track.arc_at_level(p, i, z)?
                };
                Some(seat.place(track.station(Run::Over, p)?.on_arc(s)))
            };
            let [Some(a), Some(b)] = [1, 0].map(|half| along_wall(shop, rounds, (half, i), z))
            else {
                return Err(lost());
            };
            let curve = through(shop, &along, over, [Some(a), Some(b)])?;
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
        parts.face(sheet.surface.clone(), uses, sheet.front);
    }
    let mut walls = [Vec::new(), Vec::new()];
    for (i, (edges, rails)) in walls.iter_mut().zip(&rails).enumerate() {
        edges.push(arc(0, i)?);
        edges.extend(all(rails));
        if rounds.cut(i) {
            edges.push(arc(1, i)?);
        }
    }
    parts.walls(shop, &walls)?;
    let [bottom, top] = levels;
    let mut flats = vec![(
        bottom,
        false,
        [vec![arc(0, 0)?, arc(0, 1)?], all(&low)].concat(),
    )];
    if let Rounds::One { .. } = rounds {
        for i in (0..2).filter(|&i| rounds.cut(i)) {
            flats.push((top, true, [vec![arc(1, i)?], only(&high, i)].concat()));
        }
    } else {
        let edges = [vec![arc(1, 0)?, arc(1, 1)?], all(&high)].concat();
        flats.push((top, true, edges));
    }
    parts.planes(shop, &flats)?;
    parts.close(shop, sheets.into_iter().map(|s| s.blend).collect())
}

impl Parts {
    /// Adds a face, its front as `front` says to the filling's outside.
    pub(super) fn face(&mut self, surface: Surface, uses: Vec<RegionUse>, front: Sense) {
        self.faces.push(RegionFace { surface, uses });
        self.fronts.push(front);
    }

    /// Adds the faces on the walls of A and of B, each within its circles or lines and rails `edges`: the
    /// filling is outside them.
    pub(super) fn walls(
        &mut self,
        shop: &mut Shop<'_>,
        edges: &[Vec<usize>; 2],
    ) -> Result<(), BetweenError> {
        let lost = || BetweenError::Definition;
        for (surface, edges) in shop.walls.iter().zip(edges) {
            let ring = self.ring(edges).ok_or_else(lost)?;
            let mut uses = Vec::with_capacity(ring.len());
            for (edge, sense) in ring {
                let curve = self.edges.get(edge).map(|e| &e.curve);
                uses.push(
                    if matches!(curve, Some(Curve::Circle(_) | Curve::Line(_))) {
                        free(edge, sense)
                    } else {
                        let (pcurve, bound) = shop.pcurve(self, edge, surface)?;
                        self.lies(edge, sense, pcurve, bound)?
                    },
                );
            }
            self.face(surface.clone(), uses, Sense::Reversed);
        }
        Ok(())
    }

    /// Adds the faces on the end planes, the lower one first: each at its height, whether it is
    /// an upper one, and its edges. Each faces out of the filling.
    pub(super) fn planes(
        &mut self,
        shop: &Shop<'_>,
        flats: &[(f64, bool, Vec<usize>)],
    ) -> Result<(), BetweenError> {
        let lost = || BetweenError::Definition;
        for (height, upper, edges) in flats {
            let z = if *upper { shop.seat.z } else { -shop.seat.z };
            let origin = shop.at(Vec3::new(0.0, 0.0, *height));
            let frame = Frame::new(origin, z, shop.seat.x).ok_or_else(lost)?;
            let ring = self.ring(edges).ok_or_else(lost)?;
            let uses = ring.into_iter().map(|(e, s)| free(e, s)).collect();
            self.face(Surface::Plane(Plane::new(frame)), uses, Sense::Forward);
        }
        Ok(())
    }

    /// The filling of the faces added: its rounds, with their definitions `blends`, then its
    /// walls, then its planes.
    pub(super) fn close(
        self,
        shop: &Shop<'_>,
        blends: Vec<Blend>,
    ) -> Result<Filling, BetweenError> {
        let made = blends.len();
        let (body, ids) =
            fronted_region(&self.points, self.edges, self.faces, &self.fronts, shop.doc)
                .map_err(|e| BetweenError::Filling(Box::new(e)))?;
        let id = |k: usize| ids.get(k).copied().ok_or(BetweenError::Definition);
        Ok(Filling {
            body,
            start: id(made + 2)?,
            ends: ids.iter().skip(made + 3).copied().collect(),
            walls: [id(made)?, id(made + 1)?],
            rounds: ids.iter().copied().zip(blends).collect(),
        })
    }

    /// A use of `edge` within `bound` of its surface, which the edge states too.
    pub(super) fn lies(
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

/// A use of `edge` whose pcurve the writer finds, exactly.
fn free(edge: usize, sense: Sense) -> RegionUse {
    RegionUse {
        edge,
        sense,
        pcurve: None,
        bound: None,
    }
}

/// Whether the front of `surface` faces the ball about `centre` where it is `at`.
pub(super) fn facing(surface: &Surface, at: Point2, centre: Point3) -> Option<Sense> {
    let n = surface.normal(at, [Approach::Above; 2])?;
    let towards = centre - surface.point(at);
    Some(if Vec3::from(n).dot(towards) > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

/// An edge's record: its curve is proved within `bound` of the surfaces it lies on.
pub(super) fn on_surfaces(bound: f64) -> Option<Arc<Recorded>> {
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
    pub(super) fn at(&self, p: Vec3) -> Point3 {
        self.seat.place(p)
    }

    /// How near the fits of closed forms are held.
    pub(super) fn fine(&self) -> f64 {
        self.doc.resolution().zone().mm() * FINE
    }

    /// The pcurve of `edge` on `surface` and its proved distance.
    pub(super) fn pcurve(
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

    /// The proved distance of `edge` from the image of `pcurve` on `surface`.
    pub(super) fn gap(
        &mut self,
        parts: &Parts,
        edge: usize,
        surface: &Surface,
        pcurve: &Curve2,
    ) -> Result<f64, BetweenError> {
        let e = parts.edges.get(edge).ok_or(BetweenError::Definition)?;
        let allowance = self.doc.resolution().approx().mm();
        let aim = Aim::Bound {
            allowance,
            width: self.fine(),
        };
        match pcurve_edge_gap(
            surface,
            pcurve,
            &e.curve,
            &e.over,
            aim,
            self.budget,
            self.stop,
        ) {
            Ok(b) if b.upper() <= allowance => Ok(b.upper()),
            _ => {
                self.stop.check()?;
                self.spent()?;
                Err(BetweenError::Definition)
            }
        }
    }

    /// Whether the budget ran out. One that is just used up did not.
    fn spent(&mut self) -> Result<(), BetweenError> {
        self.budget.charge(0).map_err(BetweenError::Exhausted)
    }
}

/// The line across the net's `u` at `v`.
pub(super) fn row(v: f64) -> Option<Curve2> {
    Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))
        .ok()
        .map(Curve2::Line)
}

/// Where `p` lies on a plane, or on a cylinder or cone, its `u` within the first turn.
fn on_wall(surface: &Surface, p: Point3) -> Option<[f64; 2]> {
    // `u` is a parameter of the turn's four arcs, up to a part in 400 of a turn off the angle
    let (frame, arcs) = match surface {
        Surface::Plane(plane) => {
            let (frame, d) = (plane.frame(), p - plane.frame().origin());
            return Some([d.dot(frame.x().into()), d.dot(frame.y().into())]);
        }
        Surface::Cylinder(c) => (c.frame(), c.arcs()),
        Surface::Cone(c) => (c.frame(), Cone::arcs()),
        _ => return None,
    };
    let d = p - frame.origin();
    let u = arcs.of_direction(d.dot(frame.x().into()), d.dot(frame.y().into()));
    Some([u, d.dot(frame.z().into())])
}

/// The circle of side `i`'s wall at the height `z`, or the line of a flat one, and the part of it
/// between the contacts in front and behind that faces the other wall, counter-clockwise.
pub(super) fn circle(
    shop: &Shop<'_>,
    rounds: &Rounds,
    (i, z): (usize, f64),
    [front, behind]: [Vec3; 2],
) -> Option<(Curve, Extent1d)> {
    let (track, _) = rounds.of(0);
    let flank = track.flanks.get(i)?;
    let (from, to) = if i == 0 {
        (behind, front)
    } else {
        (front, behind)
    };
    if flank.flat {
        let way = if i == 0 { shop.seat.y } else { -shop.seat.y };
        let long = (to - from).length();
        let line = Line::new(shop.at(from), way).ok()?;
        return Some((Curve::Line(line), Extent1d::new(0.0, long)?));
    }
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
    Some((Curve::Circle(circle), Extent1d::new(turn(from), turn(to))?))
}

/// The direction along the circle or line of side `i`'s wall at the height `z`, where the round of
/// `half` leaves it: the round touches the wall, so its own curve at that height starts so.
pub(super) fn along_wall(
    shop: &Shop<'_>,
    rounds: &Rounds,
    (half, i): (usize, usize),
    z: f64,
) -> Option<Vec3> {
    let track = rounds.of(half).0;
    if track.flanks.get(i)?.flat {
        return Some(if i == 0 { shop.seat.y } else { -shop.seat.y });
    }
    let foot = rounds.level_point(half, *one(&END, i), z)?;
    let apart = track.apart;
    let out = Vec2::new(foot.x - if i == 0 { 0.0 } else { apart }, foot.y).normalized()?;
    Some(shop.seat.y * out.x - shop.seat.x * out.y)
}

/// The curve through `f` over `over`, along the lines `ends` at its ends where they are given,
/// refined until it is within the shop's [`Shop::fine`] of `f` between the places it is fitted at.
///
/// An end with a line is where it touches a circle of a wall. Off by an angle `a` there, it would
/// cross that circle a second time about `2 a` radii farther on, which a Boolean reads as a corner
/// of its own.
pub(super) fn through(
    shop: &mut Shop<'_>,
    f: &dyn Fn(f64) -> Option<Point3>,
    over: Extent1d,
    ends: [Option<Vec3>; 2],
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
    let lost = || BetweenError::Definition;
    let mut slopes = [None; 2];
    let starts = [(over.min(), step), (over.max(), -step)];
    for ((out, line), (at, step)) in slopes.iter_mut().zip(ends).zip(starts) {
        if let Some(line) = line {
            *out = Some(slope(at, step, line).ok_or_else(lost)?);
        }
    }
    let g = |t: f64| f(t).map(|p| p.to_vec().to_array());
    let aim = shop.fine();
    fitted(shop, &g, over, aim, slopes).map(|c| Curve::Nurbs(Arc::new(c)))
}

/// The interpolant of `f` over `over`, with `ends` its derivatives there where they are known,
/// on twice as many spans until it is within `aim` of `f` at two places inside every span. The
/// shop's budget is charged a unit for each place `f` is read at, before each pass over them.
pub(super) fn fitted<const N: usize>(
    shop: &mut Shop<'_>,
    f: &dyn Fn(f64) -> Option<[f64; N]>,
    over: Extent1d,
    aim: f64,
    ends: [Option<[f64; N]>; 2],
) -> Result<NurbsCurve<N>, BetweenError> {
    let [first, most] = SPANS;
    let mut n = first;
    while n <= most {
        shop.stop.check()?;
        shop.budget
            .charge(3 * n as u64 + 1)
            .map_err(BetweenError::Exhausted)?;
        let (curve, near) = pass(f, over, aim, ends, n).ok_or(BetweenError::Definition)?;
        if near {
            return Ok(curve);
        }
        n *= 2;
    }
    Err(BetweenError::Definition)
}

/// One pass of [`fitted`]: the interpolant on `n` spans, and whether it is within `aim`.
fn pass<const N: usize>(
    f: &dyn Fn(f64) -> Option<[f64; N]>,
    over: Extent1d,
    aim: f64,
    ends: [Option<[f64; N]>; 2],
    n: usize,
) -> Option<(NurbsCurve<N>, bool)> {
    let at = |k: f64| {
        let t = k / n as f64;
        over.min() + (over.max() - over.min()) * t
    };
    let mut ts: Vec<f64> = (0..=n).map(|k| at(k as f64)).collect();
    *ts.last_mut()? = over.max();
    let data: Vec<[f64; N]> = ts.iter().map(|&t| f(t)).collect::<Option<_>>()?;
    let [start, end] = ends.map(|d| d.map_or(End::Point, |d1| End::Tangent { d1 }));
    let curve = interpolate(&data, &ts, DEGREE, &start, &end)
        .ok()?
        .into_curve()
        .ok()?;
    let near = (0..n).all(|k| {
        [0.3, 0.7].iter().all(|share| {
            let t = at(k as f64 + share);
            f(t).zip(curve.point(t, Approach::Above).ok())
                .is_some_and(|(want, got)| {
                    let off = got.iter().zip(&want).map(|(a, b)| (a - b) * (a - b));
                    off.sum::<f64>().sqrt() <= aim
                })
        })
    });
    Some((curve, near))
}

/// A round's definition: the ball's [`Blend`] along `run` of its path over `over`, with a knot of
/// the path at each of `corners`.
pub(super) fn rolled(
    shop: &mut Shop<'_>,
    (track, run): (Track, Run),
    over: Extent1d,
    corners: &[f64],
) -> Result<Blend, BetweenError> {
    let lost = || BetweenError::Definition;
    let stations = |p: f64| track.station(run, p);
    // the centre's path; it only leads, each section is solved square to it
    let seat = *shop.seat;
    let turned = |v: Vec3| (seat.x * v.x + seat.y * v.y + seat.z * v.z).to_array();
    let centre = |p: f64| {
        let c = stations(p)?.centre;
        Some(seat.at(Point2::new(c.x, c.y), c.z).to_vec().to_array())
    };
    let mut spine = if track.law.is_some() {
        // The spine locates the station planes. For a law of centre height these are
        // normal to the axis. Keep the corner knots below for the net at the trims.
        let (a, b) = (over.min(), over.max());
        let knots = KnotVector::new(1, vec![a, a, b, b]).map_err(|_| lost())?;
        let points = [a, b].map(|z| (seat.origin + seat.z * z).to_vec().to_array());
        NurbsCurve::new(knots, points.to_vec(), None).map_err(|_| lost())?
    } else {
        let [first, last] = [over.min(), over.max()].map(|p| stations(p).map(|s| turned(s.along)));
        let ends = [first.ok_or_else(lost)?, last.ok_or_else(lost)?];
        fitted(shop, &centre, over, shop.fine(), ends.map(Some))?
    };
    // The net is the ball's own round at the knots of its path and within its bound between them.
    // Where it stands on a circle of a wall it touches that circle: off by `e` there, it would
    // meet the circle again about `sqrt(2 e r)` farther on, past the resolution for an `e` far
    // below it. So the path has a knot at each such place.
    let near = (over.max() - over.min()) * BESIDE;
    for &p in corners {
        let beside = |k: &f64| (k - p).abs() <= near;
        if !spine.knots().iter().any(beside) {
            spine = spine.insert_knot(p, 1).map_err(|_| lost())?;
        }
    }
    let mut supports = Vec::with_capacity(2);
    let walls = shop.walls;
    for (i, surface) in walls.iter().enumerate() {
        let contact = |p: f64| on_wall(surface, seat.place(*one(&stations(p)?.feet, i)));
        // Newton starts a section's feet here and solves them, so the resolution will do. `u` has a
        // jump in its second derivative at each quarter turn, which a finer fit would only chase
        let aim = shop.doc.resolution().zone().mm();
        let rail = fitted(shop, &contact, over, aim, [None; 2])?;
        let rail = Curve2::Nurbs(Arc::new(rail));
        supports.push(Support::new(Arc::new(surface.clone()), Side::Front, rail));
    }
    let supports: [Support; 2] = supports.try_into().map_err(|_| lost())?;
    Blend::new(
        supports,
        Curve::Nurbs(Arc::new(spine)),
        match track.law {
            Some(law) => Size::Law(law.clone()),
            None => Size::Constant(Length::from_mm(track.size)),
        },
        Section::Circle,
    )
    .map_err(|_| lost())
}

/// A round as a surface: its definition ([`rolled`]) and that one's certified net.
pub(super) fn sheet(
    shop: &mut Shop<'_>,
    (track, run): (Track, Run),
    over: Extent1d,
    corners: &[f64],
) -> Result<Sheet, BetweenError> {
    let lost = || BetweenError::Definition;
    let stations = |p: f64| track.station(run, p);
    let blend = rolled(shop, (track, run), over, corners)?;
    let tol = shop.doc.resolution().net_goal().mm();
    if !blend
        .balls_fold(over, tol, [false; 2], shop.stop)?
        .is_clear()
    {
        return Err(if track.law.is_some() {
            BetweenError::LawExtent
        } else {
            lost()
        });
    }
    let net = blend
        .to_nurbs(over, tol, NetFit::Exact, shop.budget, shop.stop)
        .map_err(BetweenError::net)?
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
    let front = facing(&surface, at, shop.at(station.centre)).ok_or_else(lost)?;
    Ok(Sheet {
        surface,
        blend,
        bound,
        rails,
        front,
    })
}

/// The run the round of `half` is needed over between the heights `levels`, and a little past.
pub(super) fn reach(rounds: &Rounds, half: usize, [low, high]: [f64; 2]) -> Option<Extent1d> {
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// An edge a millimetre off its surface is refused for that on every budget that holds the work of
    /// finding it, the one that it just uses up too. A smaller one ran out.
    #[test]
    fn a_refusal_that_just_uses_up_the_budget_is_not_its_end() {
        let seat = Seat {
            origin: Point3::ORIGIN,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let on = Surface::Plane(Plane::new(Frame::WORLD));
        let walls = [0, 1].map(|_| on.clone());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut parts = Parts::default();
        let ends = [0.0, 1.0].map(|x| parts.point(Point3::new(x, 0.0, 1.0)));
        let line = Line::new(Point3::new(0.0, 0.0, 1.0), Vec3::X).unwrap();
        let edge = parts.edge(line.into(), over, ends);
        let under = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        for fits in [true, false] {
            let ask = |limit: u64| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let mut shop = Shop {
                    seat: &seat,
                    walls: &walls,
                    doc: Document::default(),
                    budget: &mut budget,
                    stop: &stop,
                };
                let got = if fits {
                    shop.pcurve(&parts, edge, &on).map(|_| ())
                } else {
                    shop.gap(&parts, edge, &on, &under).map(|_| ())
                };
                (got.unwrap_err(), budget.used())
            };
            let (why, work) = ask(u64::MAX);
            assert!(
                matches!(why, BetweenError::Edge(_) | BetweenError::Definition) && work > 0,
                "{why:?} {work}"
            );
            for limit in [work, work + 1] {
                let (got, used) = ask(limit);
                assert_eq!(format!("{got:?}"), format!("{why:?}"), "{limit} of {work}");
                assert_eq!(used, work);
            }
            for limit in 0..work {
                let (got, _) = ask(limit);
                assert!(
                    matches!(&got, BetweenError::Exhausted(e) if e.limit == limit),
                    "{limit} of {work}: {got:?}"
                );
            }
        }
    }

    /// A corner no polynomial comes near is fitted on twice as many spans again and again: each
    /// pass is charged for the places it reads, and ends where the budget or the caller does.
    #[test]
    fn a_fit_is_charged_for_each_pass_and_stops() {
        let frame = Frame::WORLD;
        let seat = Seat {
            origin: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
        };
        let walls = [0, 1].map(|_| Surface::Plane(Plane::new(frame)));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let fit = |limit: u64, stop: &Stop, f: &dyn Fn(f64) -> Option<[f64; 1]>| {
            let mut budget = Budget::new(limit);
            let mut shop = Shop {
                seat: &seat,
                walls: &walls,
                doc: Document::default(),
                budget: &mut budget,
                stop,
            };
            let made = fitted(&mut shop, f, over, 1e-9, [None; 2]);
            (made.map(|_| ()), budget.used())
        };
        let corner = |t: f64| Some([(t - 0.37).abs()]);
        // 8 spans to 1024, each pass its ends and two places inside every span
        let all: u64 = (3..=10).map(|k| (3 << k) + 1).sum();
        let (made, used) = fit(1 << 20, &Stop::new(), &corner);
        assert!(matches!(made, Err(BetweenError::Definition)), "{made:?}");
        assert_eq!(used, all);
        let (made, _) = fit(100, &Stop::new(), &corner);
        assert!(matches!(made, Err(BetweenError::Exhausted(_))), "{made:?}");
        // stopped while the first pass reads
        let stop = Stop::new();
        let (made, used) = fit(1 << 20, &stop, &|t| {
            stop.set();
            corner(t)
        });
        assert!(matches!(made, Err(BetweenError::Stopped)), "{made:?}");
        assert_eq!(used, 25);
        // and a line takes one pass
        let (made, used) = fit(1 << 20, &Stop::new(), &|t| Some([t]));
        assert!(made.is_ok() && used == 25, "{made:?} {used}");
    }
}
