// Written for solidcorex. Apache-2.0.
//! The chain of edges a trace runs along, and the side of each face the ball lies on (the
//! knife-edge rule), read from the geometry.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::blend::{Section, Side};
use scx_surface::{Definition, Plane, Surface};

use crate::TraceError;
use crate::link_edge::LinkEdge;
use crate::pieces::EdgePieces;

/// Directions closer than this (the sine of the angle between unit vectors) are one: a
/// comparison to rounding of directions computed from exact data, not a tolerance.
pub(crate) const ROUNDING: f64 = 1.0e-9;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One link of a chain: the edges it runs over, and the way the chain runs along them.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Link {
    pieces: EdgePieces,
    forward: bool,
}

impl Link {
    /// A link over one edge.
    fn over(edge: EdgeId, forward: bool) -> Self {
        Self {
            pieces: edge.into(),
            forward,
        }
    }

    /// The first edge it runs over ([`EdgePieces::lead`]).
    #[must_use]
    pub const fn lead(&self) -> EdgeId {
        self.pieces.lead()
    }

    /// Whether `edge` is one of the edges it runs over.
    #[must_use]
    pub fn covers(&self, edge: EdgeId) -> bool {
        self.pieces.covers(edge)
    }

    /// The edges it runs over, first to last.
    #[must_use]
    pub const fn pieces(&self) -> &EdgePieces {
        &self.pieces
    }

    /// The one edge it runs over, for a reader that knows no pair.
    ///
    /// # Errors
    ///
    /// [`TraceError::SeveralEdges`] for a pair.
    pub(crate) fn one(&self) -> Result<EdgeId, TraceError> {
        let edge = self.lead();
        (self.pieces.single()).ok_or(TraceError::SeveralEdges { edge })
    }

    /// The edge or the pair it is traced along.
    ///
    /// # Errors
    ///
    /// Those of [`LinkEdge::of`].
    pub(crate) fn along<'a>(&self, body: &'a Brep) -> Result<LinkEdge<'a>, TraceError> {
        LinkEdge::of(body, &self.pieces)
    }

    /// The edge the chain leaves it by (`exit`), or enters it by.
    pub(crate) fn end_piece(&self, exit: bool) -> EdgeId {
        self.pieces.at_end(exit)
    }

    /// The vertex the chain leaves it at (`exit`), or enters it at.
    ///
    /// # Errors
    ///
    /// [`TraceError::NoEdge`].
    pub(crate) fn end_vertex(&self, body: &Brep, exit: bool) -> Result<VertexId, TraceError> {
        let edge = self.end_piece(exit);
        let [start, end] = body.edge(edge).ok_or(TraceError::NoEdge { edge })?.ends();
        Ok(if exit == self.forward { end } else { start })
    }

    /// Whether the chain runs along the edge's own direction.
    #[must_use]
    pub const fn is_forward(&self) -> bool {
        self.forward
    }
}

/// How far along an edge a blend's corner is taken to reach, in the blend's size. On the rods of
/// PF7209 (radius 0.49, leans 10 to 16) the two links of a parted edge are refused from 0.7 times
/// the shorter one's length on; twice leaves room for a sharper corner. It only chooses which edges
/// are joined and is measured on that one family: it proves no room for the ball anywhere, and
/// what is joined is traced and proved as any link is.
const CORNER_REACH: f64 = 2.0;

/// Whether the seam's vertex of the pair `edge` is so near one end that the blend's corner there
/// reaches it, and the other end's does not: just one of the two edges, measured along chords, is
/// no longer than [`CORNER_REACH`] times `size` (mm). An edge both corners reach over is no case
/// of a seam beside a corner, and is as it was.
pub(crate) fn in_a_corners_reach(
    body: &Brep,
    edge: &LinkEdge<'_>,
    size: f64,
) -> Result<bool, TraceError> {
    const CHORDS: u8 = 16;
    let mut within = 0;
    for e in edge.edges() {
        let (curve, [a, b]) = curve_of(body, e)?;
        let at = |i: u8| curve.point(a + (b - a) * f64::from(i) / f64::from(CHORDS));
        let long: f64 = (0..CHORDS).map(|i| (at(i + 1) - at(i)).length()).sum();
        within += usize::from(long <= CORNER_REACH * size);
    }
    Ok(within == 1)
}

/// Whether the seam that parts the pair `edge` is the cut of a net with no period in the direction
/// the seam cuts it across ([`ends_at`]): such a net ends there, and is unrolled for the rail that
/// crosses only where a link's own end is at the cut.
fn at_a_nets_cut(body: &Brep, edge: &LinkEdge<'_>) -> bool {
    let [a, b] = edge.edges();
    let (Some(a), Some(b)) = (body.edge(a), body.edge(b)) else {
        return false;
    };
    let of_b = b.ends();
    let joints = a.ends().into_iter().filter(|v| of_b.contains(v));
    let mut seams = joints
        .filter_map(|v| body.vertex(v))
        .flat_map(scx_brep::Vertex::edges);
    seams.any(|x| {
        let on: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        match on[..] {
            [f, g] if f == g => body.face(f).is_some_and(|f| ends_at(f, x.id())),
            _ => false,
        }
    })
}

/// Whether `face` is a net that ends at its own seam `x`: it has no period along the axis `x` cuts
/// it across. A period along the other axis carries nothing over this seam. A net whose seam does
/// not say which axis that is (its two uses lie apart along both, or neither) ends there too.
fn ends_at(face: scx_brep::Face<'_>, x: EdgeId) -> bool {
    let Surface::Nurbs(net) = face.surface() else {
        return false;
    };
    let domain = face.surface().domain();
    match crate::trace::apart_along(face, net, x) {
        Some([true, false]) => domain.u.period().is_none(),
        Some([false, true]) => domain.v.period().is_none(),
        _ => true,
    }
}

/// Tangent-continuous edges joined end to end, open or closed: validated once, read by
/// [`crate::trace`].
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Chain {
    links: Vec<Link>,
    closed: bool,
    /// The joints that run on by [`TANGENCY_TOL`] but turn past rounding: there the two
    /// links' sections square to their own edges hold different balls, and the trace joins
    /// them in one section, the pin's Join ([`Chain::turns_at`]).
    turned: Vec<VertexId>,
    /// The turned joints whose links' other faces meet at a sharp side edge, joined across
    /// it all the same (row `PF1613`, [`crate::join_gap`]): one link ends on the
    /// other's section ([`Chain::across_at`]).
    across: Vec<VertexId>,
    /// Those of [`Chain::across`] joined by the first-order bound
    /// ([`crate::join_gap::Across::Behind`]): the link the side edge does not lean toward
    /// runs on past the vertex to the other's section ([`Chain::behind_at`]).
    behind: Vec<VertexId>,
    /// Every joint whose links' other faces meet at a sharp side edge, joined across it,
    /// turned or not: at any other joint the plan read the side edge there smooth (row
    /// `PF2876`, [`Chain::plain_at`]).
    sharp: Vec<VertexId>,
    /// Row `PF2602`: whether the chain is one open edge ending at a vertex where another
    /// asked edge ends (a corner the blend builds), so that it may start a quarter in where
    /// its middle is off its faces ([`Chain::cornered`]).
    cornered: bool,
    /// The chamfer's wedge chain, where it reaches past this chain's ends: the asked edges
    /// that run on into this chain's within [`TANGENCY_TOL`] across sharp side edges, where
    /// the plan mitres them (the pin's `chains_among`, which `two_offsets` measures one
    /// chamfer along; row `PF2754`), in this chain's direction. Its
    /// links' wedges and offsets are read along it ([`crate::wedge::measured`]).
    wedge: Option<Box<Chain>>,
}

impl Chain {
    /// Refuses a link over several edges, in this chain or the one its wedge is measured along
    /// (row `PF7118`): what takes a chain that starts off its face, or trims it as a whole,
    /// reads a link's one edge.
    ///
    /// # Errors
    ///
    /// [`TraceError::SeveralEdges`].
    pub(crate) fn one_edge_each(&self) -> Result<(), TraceError> {
        let wedge = self.wedge.iter().flat_map(|w| &w.links);
        match self
            .links
            .iter()
            .chain(wedge)
            .find(|l| l.pieces.iter().count() > 1)
        {
            Some(l) => Err(TraceError::SeveralEdges { edge: l.lead() }),
            None => Ok(()),
        }
    }

    /// [`Self::one_edge_each`] for the chain this one's wedge is measured along alone.
    ///
    /// # Errors
    ///
    /// [`TraceError::SeveralEdges`].
    pub(crate) fn wedge_of_one_edge_each(&self) -> Result<(), TraceError> {
        self.wedge.as_ref().map_or(Ok(()), |w| w.one_edge_each())
    }

    /// This chain with its two links as one, where a support's own seam parts one edge in the two
    /// and the chain is nothing else (rows `PF7118`, `PF7209`): open, no vertex of it turned or
    /// joined across a side edge, no wedge of another chain, and at each of its two ends another
    /// edge is blended (`asked`), so it ends at a corner of the blend, and the seam's vertex is
    /// within the blend's reach of just one of them ([`in_a_corners_reach`]): the corner takes that
    /// link's length up and leaves no room for the joint. Any other chain is as it was, its two
    /// links blended one after the other: also where a pair would run out at an end, where its
    /// faces are not proved to cross at each end and at the seam, on one side of each other there
    /// (the blend closes to a point where they are tangent, [`crate::wedge::crosses_through`]),
    /// where the seam is the cut of a net with no period across it ([`at_a_nets_cut`]), and where a chamfer needs the
    /// curve its faces meet in, which is written for one edge ([`crate::trace::rim::is_asked`]).
    ///
    /// # Errors
    ///
    /// Those of [`LinkEdge::of`] but for two edges that are no such pair.
    pub(crate) fn over_the_edge(
        mut self,
        body: &Brep,
        (size, section): (f64, Section),
        asked: impl Fn(EdgeId) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, TraceError> {
        let plain = !self.closed
            && self.wedge.is_none()
            && [&self.turned, &self.across, &self.behind, &self.sharp]
                .iter()
                .all(|v| v.is_empty());
        if let ([a, b], true) = (self.links.as_slice(), plain)
            && a.forward == b.forward
        {
            let pieces = EdgePieces::pair([a.lead(), b.lead()]);
            match LinkEdge::of(body, &pieces) {
                Ok(edge) => {
                    let corner = |v: VertexId| {
                        body.vertex(v).is_some_and(|v| {
                            v.edges().any(|x| !pieces.covers(x.id()) && asked(x.id()))
                        })
                    };
                    if edge.ends(body)?.into_iter().all(corner)
                        && in_a_corners_reach(body, &edge, size)?
                        && crate::wedge::crosses_through(body, edge.edges(), budget, stop)?
                        && !at_a_nets_cut(body, &edge)
                        && !(section == Section::Chord
                            && crate::trace::rim::is_asked(body, &pieces, size)?)
                    {
                        let forward = a.forward;
                        self.links = vec![Link { pieces, forward }];
                    }
                }
                Err(TraceError::SeveralEdges { .. }) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(self)
    }

    /// An open chain of one link over two edges.
    #[cfg(test)]
    pub(crate) fn over_pair(edges: [EdgeId; 2]) -> Self {
        Self {
            links: vec![Link {
                pieces: EdgePieces::pair(edges),
                forward: true,
            }],
            closed: false,
            turned: Vec::new(),
            across: Vec::new(),
            behind: Vec::new(),
            sharp: Vec::new(),
            cornered: false,
            wedge: None,
        }
    }

    /// The chain of `edges` of `body`, in order.
    ///
    /// # Errors
    ///
    /// [`TraceError::EmptyChain`], [`TraceError::NoEdge`], [`TraceError::Repeated`],
    /// [`TraceError::Collapsed`], [`TraceError::Gap`] where an edge does not start where the
    /// one before it ends, and [`TraceError::NotSmooth`] where the chain turns at a vertex
    /// (the closing vertex of a closed chain included).
    pub fn new(body: &Brep, edges: &[EdgeId]) -> Result<Self, TraceError> {
        Self::rolled(body, edges, None, false)
    }

    /// [`Chain::new`] for a blend of size `size`: a joint may also turn by less than the
    /// pin's tangency tolerance ([`Turns`]). With `open`, the chain is open even where its
    /// last edge ends where its first starts: the plan does not link them there (row
    /// `PF1613`: two arcs of a window's rim, joined across a sharp side edge at one vertex
    /// and mitred at the other, are one open chain from the mitre round to it).
    pub(crate) fn rolled(
        body: &Brep,
        edges: &[EdgeId],
        size: Option<Length>,
        open: bool,
    ) -> Result<Self, TraceError> {
        let turns = Turns::of(size);
        let Some(&first) = edges.first() else {
            return Err(TraceError::EmptyChain);
        };
        let mut seen = std::collections::BTreeSet::new();
        for &e in edges {
            if !seen.insert(e) {
                return Err(TraceError::Repeated { edge: e });
            }
            curve_of(body, e)?;
        }
        let ends = |e: EdgeId| -> Result<[VertexId; 2], TraceError> {
            let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
            Ok([edge.start().id(), edge.end().id()])
        };
        let [s0, e0] = ends(first)?;
        let forward = match edges.get(1) {
            None => true,
            Some(&next) => {
                let [s1, e1] = ends(next)?;
                if e0 == s1 || e0 == e1 {
                    true
                } else if s0 == s1 || s0 == e1 {
                    false
                } else {
                    return Err(TraceError::Gap { edge: next });
                }
            }
        };
        let mut links = vec![Link::over(first, forward)];
        let mut turned = Vec::new();
        let mut exit = if forward { e0 } else { s0 };
        let entry = if forward { s0 } else { e0 };
        for &e in edges.iter().skip(1) {
            let [s, t] = ends(e)?;
            let forward = if s == exit {
                true
            } else if t == exit {
                false
            } else {
                return Err(TraceError::Gap { edge: e });
            };
            let prev = links
                .last()
                .cloned()
                .unwrap_or_else(|| Link::over(e, forward));
            let next = Link::over(e, forward);
            if smooth_join(body, &prev, &next, exit, turns)? {
                turned.push(exit);
            }
            links.push(next);
            exit = if forward { t } else { s };
        }
        let closed = exit == entry && !open;
        if closed {
            let last = links
                .last()
                .cloned()
                .unwrap_or_else(|| Link::over(first, forward));
            let head = links.first().unwrap_or(&last);
            if smooth_join(body, &last, head, exit, turns)? {
                turned.push(exit);
            }
        }
        Ok(Self {
            links,
            closed,
            turned,
            across: Vec::new(),
            behind: Vec::new(),
            sharp: Vec::new(),
            cornered: false,
            wedge: None,
        })
    }

    /// The links, in order.
    #[must_use]
    pub fn links(&self) -> &[Link] {
        &self.links
    }

    /// `size` as each link asks it: a chamfer whose first face is one link's carries that side
    /// on along the chain (#24995, the pin's `sides_kept_along_chains`), each link's first face
    /// the one on the same side as the link before's: its first face where the link holds it,
    /// else the link's face beside the one before's other face. Any other size, or a chamfer
    /// whose first face no link holds, is each link's as asked.
    pub(crate) fn link_sizes(&self, body: &Brep, size: &crate::Size) -> Vec<crate::Size> {
        let n = self.links.len();
        let asked = vec![size.clone(); n];
        let crate::Size::Chamfer(chamfer) = size else {
            return asked;
        };
        let along = match *chamfer {
            crate::Chamfer::Distances { along, .. }
            | crate::Chamfer::Offsets { along, .. }
            | crate::Chamfer::DistanceAngle { along, .. } => along,
            crate::Chamfer::Equal(_) => return asked,
        };
        let faces: Vec<Option<[FaceId; 2]>> = self
            .links
            .iter()
            .map(|l| {
                // a joined link's edges lie between the same two, in the same order
                let mut f = l.pieces().faces(body);
                Some([f.next()?, f.next()?])
            })
            .collect();
        let holds = |k: usize, f: FaceId| {
            faces
                .get(k)
                .copied()
                .flatten()
                .is_some_and(|p| p.contains(&f))
        };
        let Some(k0) = (0..n).find(|&k| holds(k, along)) else {
            return asked;
        };
        let mut alongs: Vec<FaceId> = vec![along; n];
        // the link's first face on the side of `prev`'s first face `a`
        let next = |k: usize, prev: usize, a: FaceId| -> FaceId {
            let (Some([p0, p1]), Some([f0, f1])) = (
                faces.get(prev).copied().flatten(),
                faces.get(k).copied().flatten(),
            ) else {
                return a;
            };
            if f0 == a || f1 == a {
                return a;
            }
            let other = if p0 == a { p1 } else { p0 };
            match (f0 == other, f1 == other) {
                (true, false) => f1,
                (false, true) => f0,
                _ => a,
            }
        };
        for k in k0 + 1..n {
            let a = alongs.get(k - 1).copied().unwrap_or(along);
            if let Some(slot) = alongs.get_mut(k) {
                *slot = next(k, k - 1, a);
            }
        }
        for k in (0..k0).rev() {
            let a = alongs.get(k + 1).copied().unwrap_or(along);
            if let Some(slot) = alongs.get_mut(k) {
                *slot = next(k, k + 1, a);
            }
        }
        alongs
            .into_iter()
            .map(|a| crate::Size::Chamfer(chamfer.with_along(|_| a)))
            .collect()
    }

    /// Whether the last edge ends where the first starts.
    #[must_use]
    pub const fn is_closed(&self) -> bool {
        self.closed
    }

    /// Whether the chain's joint at `v` turns past rounding, within [`TANGENCY_TOL`]: its
    /// links are traced to one section there (the pin's Join).
    pub(crate) fn turns_at(&self, v: VertexId) -> bool {
        self.turned.contains(&v)
    }

    /// The chain with its joints at `across` joined across a sharp side edge (row `PF1613`,
    /// the plan's [`crate::join_gap::joins_across`]).
    #[must_use]
    /// Those in `behind` too are joined by the first-order bound ([`Chain::behind_at`]).
    pub(crate) fn joined_across(
        mut self,
        across: &std::collections::BTreeSet<VertexId>,
        behind: &std::collections::BTreeSet<VertexId>,
    ) -> Self {
        self.sharp = across.iter().copied().collect();
        self.across = self
            .turned
            .iter()
            .copied()
            .filter(|v| across.contains(v))
            .collect();
        self.behind = self
            .across
            .iter()
            .copied()
            .filter(|v| behind.contains(v))
            .collect();
        self
    }

    /// The chain, told whether it is one open edge ending at a corner of the blend (row
    /// `PF2602`, read by the trace's quarter start: [`Chain::is_cornered`]).
    pub(crate) const fn cornered(mut self, cornered: bool) -> Self {
        self.cornered = cornered;
        self
    }

    /// The chain, told its chamfer's wedge chain where that reaches past it ([`Chain::wedge`],
    /// row `PF2754`).
    #[must_use]
    pub(crate) fn wedged(mut self, wedge: Option<Self>) -> Self {
        self.wedge = wedge.map(Box::new);
        self
    }

    /// The chamfer's wedge chain this chain's links are measured along: the asked edges that
    /// run on into it within [`TANGENCY_TOL`] past sharp side edges the plan mitres (the
    /// pin's `chains_among`, row `PF2754`); `None` where it is this chain.
    pub(crate) fn wedge(&self) -> Option<&Self> {
        self.wedge.as_deref()
    }

    /// Row `PF2602`: whether the chain is one open edge ending at a corner of the blend.
    pub(crate) const fn is_cornered(&self) -> bool {
        self.cornered
    }

    /// Whether the joint at `v` is joined across a sharp side edge by the first-order bound
    /// ([`crate::join_gap::Across::Behind`]): the owning link's section (the link the side
    /// edge leans toward) may stand past the other link's end, by at most the body's
    /// intersection tolerance, so the other link's march runs on past the vertex to its plane.
    pub(crate) fn behind_at(&self, v: VertexId) -> bool {
        self.behind.contains(&v)
    }

    /// How many joints [`Chain::behind_at`] looks through.
    pub(crate) const fn behind_count(&self) -> usize {
        self.behind.len()
    }

    /// Row `PF2876`: whether the joint at `v` is a plain Join, the side edge between its
    /// links' other faces read smooth by the plan (the rounds' reach and the creases near
    /// taken into account, `plan::side_at`), not joined across a sharp one.
    pub(crate) fn plain_at(&self, v: VertexId) -> bool {
        self.links.len() > 1 && !self.sharp.contains(&v)
    }

    /// Whether the joint at `v` is joined across a sharp side edge ([`Chain::joined_across`]):
    /// the Join section there is one link's, and the other link's rails end where they cross
    /// its plane. The pin always takes the first link's, in the plane through `v` square to
    /// its edge (`FilletBrep::calc_join_section`). scx takes the first link's too, but at a
    /// joint by the first-order bound ([`Chain::behind_at`]) whose side edge leans toward the
    /// second link it takes the second's.
    pub(crate) fn across_at(&self, v: VertexId) -> bool {
        self.across.contains(&v)
    }
}

/// The edge's curve and interval.
pub(crate) fn curve_of(body: &Brep, e: EdgeId) -> Result<(&Curve, [f64; 2]), TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    match edge.shape() {
        EdgeShape::Curve { curve, interval } => Ok((curve, [interval.min(), interval.max()])),
        EdgeShape::Collapsed => Err(TraceError::Collapsed { edge: e }),
    }
}

/// The sense of face `f`'s fin on edge `e` (row PF5695: the side of a seam a face rolled off
/// lies on, [`scx_surface::blend::RolledOff::fin`]); [`TraceError::NotTwoFaces`] where `f` has
/// no one fin on `e` (a seam the face meets twice has no one side).
pub(crate) fn fin_sense(body: &Brep, e: EdgeId, f: FaceId) -> Result<Sense, TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let mut fins = edge.fins().filter(|fin| fin.face == f);
    match (fins.next(), fins.next()) {
        (Some(fin), None) => Ok(fin.sense),
        _ => Err(TraceError::NotTwoFaces { edge: e }),
    }
}

/// How far the curve of `edge` may stand from where the edge is: the accuracy it records, and
/// never less than the zone of `body`, which an edge with nothing recorded is within.
pub(crate) fn accuracy(body: &Brep, edge: scx_brep::Edge<'_>) -> f64 {
    let zone = body.resolution().zone().mm();
    edge.accuracy()
        .map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// A tangent read along the chain: its unit direction and how far that direction may
/// stand from the one its exact data gives, by the rounding of the curve's stored
/// coordinates ([`direction_swing`]).
#[derive(Debug, Clone, Copy)]
struct Tangent {
    unit: Vec3,
    rounding: f64,
}

/// The angle (radians) under which two blended edges' end tangents continue each other: the
/// pin's tangency tolerance, the fillet solvers' `tan_tol_deg`, 10 degrees where the caller
/// gives none (solidcore `fillet_executive/p2.rs`, the `SmFilletExecutive` parameters'
/// default), which its corner classification passes to `sm_TestG1Continuity`
/// (`fillet_corner/p3.rs` `create`, `blend_corner::classify`). scx's blend options carry none
/// of the pin's tolerances, so this is the pin's default, fixed.
pub(crate) const TANGENCY_TOL: f64 = 10.0 * (core::f64::consts::PI / 180.0);

/// Whether two unit directions stand within [`TANGENCY_TOL`] of each other, that angle itself
/// included (row `PF8740`): it is measured to [`ROUNDING`], so that two edges drawn 10 degrees
/// apart are read the same whatever the size of the part and wherever it stands, and not by the
/// last bits of their tangents. The pin compares without the margin: at just 10 degrees it ends
/// square for most shapes, and for a few by the size of the part.
pub(crate) fn within_tangency(a: Vec3, b: Vec3) -> bool {
    let (sin, cos) = (a.cross(b).length(), a.dot(b));
    cos > 0.0 && fmath::atan2(sin, cos) <= TANGENCY_TOL + ROUNDING
}

/// How much two blended edges' tangents may turn at their joint and the edges still run on into
/// each other: the pin's `sm_TestG1Continuity` (solidcore `fillet_corner/g1.rs`
/// `test_g1_continuity`), the angle between the end tangents under [`TANGENCY_TOL`], whatever
/// the blend's size or the edges' records. Without a blend only a joint parallel to rounding
/// runs on.
///
/// Unlike the pin's test, which folds the angle into `[0, pi / 2]`, a joint where the next edge
/// turns back does not run on: a chain runs one way.
#[derive(Debug, Clone, Copy)]
struct Turns {
    /// Whether a blend is asked: only then does a turn within [`TANGENCY_TOL`] run on.
    blended: bool,
}

impl Turns {
    const fn of(size: Option<Length>) -> Self {
        Self {
            blended: size.is_some(),
        }
    }

    /// How `b` runs on from `a`: `Some(false)` parallel to rounding, `Some(true)` turned within
    /// [`TANGENCY_TOL`], `None` where it does not run on.
    fn joint(self, a: Tangent, b: Tangent) -> Option<bool> {
        if a.unit.dot(b.unit) > 0.0 && a.parallel(b) {
            Some(false)
        } else {
            (self.blended && within_tangency(a.unit, b.unit)).then_some(true)
        }
    }
}

impl Tangent {
    /// Whether the edge has a direction here: its derivative is finite and not 0.
    fn is_read(self) -> bool {
        self.unit.length().is_finite()
    }

    /// Whether `self` and `other` are parallel (either sense) to rounding: the sine of the
    /// angle between them within [`ROUNDING`] and both directions' own rounding.
    fn parallel(self, other: Self) -> bool {
        self.unit.cross(other.unit).length() <= ROUNDING + self.rounding + other.rounding
    }
}

/// Whether two splines run in one direction where they are read, each at its parameter from its
/// side: proved within [`ROUNDING`] of each other by their stored data, the rounding each
/// direction is read with counted against it and not for it (row `PF7288`,
/// [`scx_nurbs::deviation::heading`]). Where a direction is not read, or its rounding leaves the
/// question open, they are not proved to.
pub(crate) fn one_direction(
    (a, ta, from): (&NurbsCurve<3>, f64, Approach),
    (b, tb, side): (&NurbsCurve<3>, f64, Approach),
) -> bool {
    let read = scx_nurbs::deviation::heading;
    let (Some((a, ea)), Some((b, eb))) = (read(a, ta, from), read(b, tb, side)) else {
        return false;
    };
    let (a, b) = (Vec3::from(a), Vec3::from(b));
    a.dot(b) > 0.0 && a.cross(b).length() + ea + eb + gamma(16) <= ROUNDING
}

/// The unit tangent of `link`'s edge at its end at the join, along the chain.
fn chain_tangent(body: &Brep, link: &Link, at_exit: bool) -> Result<Tangent, TraceError> {
    // the edge at the join, on its own parameter: a pair's far edge has its joint elsewhere
    let (curve, [a, b]) = curve_of(body, link.end_piece(at_exit))?;
    // the end the join is at: the exit of a link runs at its far end along the chain
    let at_end = at_exit == link.forward;
    let (t, side) = if at_end {
        (b, Approach::Below)
    } else {
        (a, Approach::Above)
    };
    Ok(tangent_at(curve, t, side, link.forward))
}

/// The unit tangent of `curve` at `t` from `side`, reversed unless `forward`.
fn tangent_at(curve: &Curve, t: f64, side: Approach, forward: bool) -> Tangent {
    let d = curve.jet::<1>(t, side).d[0];
    let speed = d.length();
    let d = if forward { d } else { -d };
    let (size, by) = direction_swing(curve, t, side, speed);
    let or_unread = |x: f64| if x.is_nan() { f64::INFINITY } else { x };
    let rounding = or_unread(gamma(32) * size * by);
    Tangent {
        unit: d / speed,
        rounding,
    }
}

/// How far the direction of `curve`'s derivative at `t` (of length `speed`), as a sine,
/// may stand from the direction its exact data gives, by the rounding of the stored
/// coordinates the derivative is read from (row MR1s; 74 MR1s as built).
///
/// An analytic curve's derivative is a combination of its frame's unit axes, wherever
/// the frame is, so it adds nothing past [`ROUNDING`]. A NURBS curve's is a combination
/// of its control points whose coefficients sum to zero, `sum N'_i P_i` (with the
/// weights' terms for a rational one), so a rounding of `delta` in each point moves it by
/// up to `delta` times the sum `S` of the coefficients' sizes, and its direction by
/// `delta S / speed`. A moved copy's points are rounded to their size (a point 1e6 out
/// to about 1e-10), so the closing tangents of a traced loop that meet to 1e-13 in place
/// differ by 7e-9 a million out, past [`ROUNDING`], though the loop is the same. `delta`
/// is `gamma_32` of the largest point read, as [`scx_num::tol::within_contact_tol`] takes
/// a length read off two copies of the same geometry; in place it adds about 1e-12.
///
/// Gives the size of the largest point read, and `S / speed`; that is infinite where the basis
/// cannot be read.
fn direction_swing(curve: &Curve, t: f64, side: Approach, speed: f64) -> (f64, f64) {
    let Curve::Nurbs(n) = curve else {
        return (0.0, 0.0);
    };
    let Ok(jet) = n.knot_vector().basis_jet::<1>(t, side) else {
        return (1.0, f64::INFINITY);
    };
    let (Some(values), Some(slopes)) = (jet.row(0), jet.row(1)) else {
        return (1.0, f64::INFINITY);
    };
    let first = jet.first();
    let Some(points) = n.points().get(first..first + values.len()) else {
        return (1.0, f64::INFINITY);
    };
    let size = points
        .iter()
        .map(|p| Vec3::new(p[0], p[1], p[2]).length())
        .fold(0.0, f64::max);
    let sensitivity: f64 = match n.weights() {
        None => slopes.iter().map(|x| x.abs()).sum(),
        Some(w) => {
            let Some(w) = w.get(first..first + values.len()) else {
                return (1.0, f64::INFINITY);
            };
            // C' = (sum N'_i w_i P_i - W' C) / W, C = sum N_i w_i P_i / W: a move of P_i
            // moves C' by up to (|N'_i| + N_i |W'| / W) w_i / W.
            let big_w: f64 = values.iter().zip(w).map(|(v, w)| v * w).sum();
            let big_w1: f64 = slopes.iter().zip(w).map(|(v, w)| v * w).sum();
            values
                .iter()
                .zip(slopes)
                .zip(w)
                .map(|((v, s), w)| (s.abs() + v * big_w1.abs() / big_w) * w / big_w)
                .sum()
        }
    };
    (size, sensitivity / speed)
}

/// How a chain runs on over a joint ([`joint`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Joint {
    /// The curves run on, parallel to rounding.
    Straight,
    /// Only a fitted edge's faces say they run on ([`fitted_joint`], row PF840), in a chain
    /// with no blend asked: blended, such a joint turns ([`Joint::Turned`], row PF1001).
    Fitted,
    /// A blended chain turns there within the pin's tangency tolerance ([`Turns`]): the two
    /// runs join at one section (row PF979).
    Turned,
}

/// How `next` runs on from `prev` at their joint: parallel, then, unblended, as a fitted
/// edge's faces say, then, blended, turned within [`TANGENCY_TOL`] (the pin's
/// `sm_TestG1Continuity`, a fitted joint's 2e-4 rad among them: row PF1001); `None` where it
/// does not run on.
fn continues(
    body: &Brep,
    prev: &Link,
    next: &Link,
    turns: Turns,
) -> Result<Option<Joint>, TraceError> {
    let a = chain_tangent(body, prev, true)?;
    let b = chain_tangent(body, next, false)?;
    if a.unit.dot(b.unit) <= 0.0 {
        return Ok(None);
    }
    if a.parallel(b) {
        return Ok(Some(Joint::Straight));
    }
    if !turns.blended && fitted_joint(body, prev, next, [a.unit, b.unit]).is_some() {
        return Ok(Some(Joint::Fitted));
    }
    Ok((turns.joint(a, b) == Some(true)).then_some(Joint::Turned))
}

/// The chain's unit direction at the joint of `prev` and `next` where a fitted edge hides
/// that they run on (row PF840). `read` are the directions their curves give there.
///
/// A fitted edge's end derivative is only as good as its fit (2e-4 rad on a rolled round's
/// end arc), but the edge is where its two faces cross, and their normals at the joint give
/// its tangent as exactly as the faces are stored. So a NURBS edge whose ends can be turned
/// ([`turns`]) answers its faces' direction, an analytic one its own, and the two are held
/// to [`ROUNDING`] as any joint. Read only where the curves themselves part by no more
/// than [`PARALLEL_ANGLE_RAD`], the pin's angle for a smooth joint (`test_g1_continuity`):
/// a joint that turns costs nothing here.
fn fitted_joint(body: &Brep, prev: &Link, next: &Link, read: [Vec3; 2]) -> Option<Vec3> {
    let [a, b] = read;
    let apart = a.cross(b).length();
    if apart.is_nan() || apart > fmath::sin(PARALLEL_ANGLE_RAD) {
        return None;
    }
    let of = |link: &Link, at_exit: bool, unit: Vec3| {
        let (curve, _) = curve_of(body, link.end_piece(at_exit)).ok()?;
        if !matches!(curve, Curve::Nurbs(_)) {
            return Some(unit);
        }
        let d = faces_tangent(body, link.pieces(), at_exit == link.forward)?;
        Some(if d.dot(unit) < 0.0 { -d } else { d })
    };
    let (a, b) = (of(prev, true, a)?, of(next, false, b)?);
    (a.cross(b).length() <= ROUNDING && a.dot(b) > 0.0).then_some(a)
}

/// The unit direction (either sense) the two faces of `pieces` cross in at its end (its last
/// parameter `at_end`, else its first); `None` where they meet there within
/// [`PARALLEL_ANGLE_RAD`], or the edge's end cannot be turned onto it ([`turns`]), or a
/// face has no normal there. A net face is read as an analytic one: the edge is where the
/// body's faces cross, whatever their kind, so their normals give its direction as the body
/// has it. A net's own fit is the face's, and the joint is held to [`ROUNDING`] all the same,
/// so a corner stays a corner unless the net's normal turns by the corner's own angle to the
/// bit (row PF840, the concave round first).
fn faces_tangent(body: &Brep, pieces: &EdgePieces, at_end: bool) -> Option<Vec3> {
    // over a pair the edge ends where the two of them do: neither runs the curve's whole length
    let e = LinkEdge::of(body, pieces).ok()?;
    let (curve, [a, b]) = e.curve(body).ok()?;
    let Curve::Nurbs(c) = curve else { return None };
    if !turns(c, [a, b]) {
        return None;
    }
    let p = curve.point(if at_end { b } else { a });
    let faces = e.faces(body);
    let (f, g) = (*faces.first()?, *faces.get(1)?);
    let d = normal_at(body, f, p)?.cross(normal_at(body, g, p)?);
    let l = d.length();
    (l > fmath::sin(PARALLEL_ANGLE_RAD)).then(|| d / l)
}

/// The normal of face `f` at its point nearest `p`; `None` where it has none.
fn normal_at(body: &Brep, f: FaceId, p: Point3) -> Option<Vec3> {
    let s = body.face(f)?.surface();
    let near = s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?;
    Some(s.normal(near.foot().at, ABOVE)?.as_vec())
}

/// Whether each end of `c` over `over` can be turned by its second point alone: the edge
/// runs the curve's whole clamped length, and the two ends' second points differ.
fn turns(c: &NurbsCurve<3>, over: [f64; 2]) -> bool {
    let d = c.domain();
    let k = c.knots();
    let p = c.degree();
    let clamped =
        k.get(p) == k.first() && k.len().checked_sub(p + 1).and_then(|i| k.get(i)) == k.last();
    over == [d.min(), d.max()] && clamped && c.points().len() >= 4
}

/// Whether the joint at `vertex` turns ([`Joint::Turned`]), where it runs on; else
/// [`TraceError::NotSmooth`].
fn smooth_join(
    body: &Brep,
    prev: &Link,
    next: &Link,
    vertex: VertexId,
    turns: Turns,
) -> Result<bool, TraceError> {
    let j = continues(body, prev, next, turns)?.ok_or(TraceError::NotSmooth { vertex })?;
    Ok(j == Joint::Turned)
}

/// Whether edge `b` runs on from edge `a` at their shared vertex `v` without turning, by
/// the test [`Chain::new`] holds its joints to: a chain may pass through `v` from `a` to `b`.
/// `a` and `b` may be one closed edge.
pub(crate) fn runs_on(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> Result<bool, TraceError> {
    rolls_on(body, a, b, v, None)
}

/// [`runs_on`] for two edges blended at size `size` ([`Chain::rolled`]'s joints).
pub(crate) fn rolls_on(
    body: &Brep,
    a: EdgeId,
    b: EdgeId,
    v: VertexId,
    size: Option<Length>,
) -> Result<bool, TraceError> {
    let ea = body.edge(a).ok_or(TraceError::NoEdge { edge: a })?;
    let eb = body.edge(b).ok_or(TraceError::NoEdge { edge: b })?;
    let prev = Link::over(a, ea.end().id() == v);
    let next = Link::over(b, eb.start().id() == v);
    Ok(continues(body, &prev, &next, Turns::of(size))?.is_some())
}

/// Whether edges `a` and `b` touch at their shared vertex `v`: their tangents there are
/// parallel, by [`Chain::new`]'s joint test, whether `b` runs on from `a` or turns back. A
/// tangent that cannot be read is parallel to none; a caller that acts on `false` asks
/// [`touch_read`].
pub(crate) fn touch(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> Result<bool, TraceError> {
    Ok(touch_read(body, a, b, v)?.unwrap_or(false))
}

/// [`touch`], or `None` where either edge has no tangent to read at `v` (its first derivative
/// is 0 there, as at a repeated end control point): neither parallel nor not (row `PF6562`).
pub(crate) fn touch_read(
    body: &Brep,
    a: EdgeId,
    b: EdgeId,
    v: VertexId,
) -> Result<Option<bool>, TraceError> {
    let ea = body.edge(a).ok_or(TraceError::NoEdge { edge: a })?;
    let eb = body.edge(b).ok_or(TraceError::NoEdge { edge: b })?;
    let ta = chain_tangent(body, &Link::over(a, ea.end().id() == v), true)?;
    let tb = chain_tangent(body, &Link::over(b, eb.start().id() == v), false)?;
    Ok((ta.is_read() && tb.is_read()).then(|| ta.parallel(tb)))
}

/// The unit direction in which edge `e` leaves its end `v`, read on its own side of `v`, and how far
/// that may turn by the rounding it is read with, as a sine. `None` where it has none, or nothing bounds that, or where both its
/// ends are at `v`. What the edge records of its place says nothing of its direction, and is not read.
pub(crate) fn leaving(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Vec3, f64)> {
    let edge = body.edge(e)?;
    let (curve, [a, b]) = curve_of(body, e).ok()?;
    let from_start = edge.start().id() == v;
    if from_start == (edge.end().id() == v) {
        return None;
    }
    let (t, side) = if from_start {
        (a, Approach::Above)
    } else {
        (b, Approach::Below)
    };
    let tangent = tangent_at(curve, t, side, from_start);
    (tangent.is_read() && tangent.rounding.is_finite()).then_some((tangent.unit, tangent.rounding))
}

/// The edge read at one of its points: the faces in fin order, each one's foot of the
/// point, unit natural normal and unit direction from the edge into the face.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Reading {
    pub(crate) p: Point3,
    pub(crate) faces: [FaceId; 2],
    pub(crate) uv: [Point2; 2],
    pub(crate) n: [Vec3; 2],
    pub(crate) into: [Vec3; 2],
}

impl Reading {
    /// Reads face `k`, a net taken as the plane `p`, as that plane beside a straight edge along
    /// `dir`: its normal and the direction into it, on the sides the net's own were (row
    /// `PF8120`). The net's tangent plane at the edge is another plane where the net bows: a
    /// section read from it stands off `p` by the bow's slope times its setback.
    pub(crate) fn stand_on(&mut self, k: usize, p: &Plane, dir: Vec3) {
        let z: Vec3 = p.frame().z().into();
        let (Some(n), Some(into)) = (self.n.get_mut(k), self.into.get_mut(k)) else {
            return;
        };
        let Some(along) = z.cross(dir).normalized().map(Vec3::from) else {
            return;
        };
        *n = if z.dot(*n) < 0.0 { -z } else { z };
        *into = if along.dot(*into) < 0.0 {
            -along
        } else {
            along
        };
    }
}

/// The outward unit normal of face `f` where `natural` is its surface's natural unit normal:
/// reversed where the face's front side is the material.
pub(crate) fn outward(body: &Brep, f: FaceId, natural: Vec3) -> Option<Vec3> {
    let face = body.face(f)?;
    Some(if face.shell(FaceSide::Front).region().is_solid() {
        -natural
    } else {
        natural
    })
}

/// Whether the body's material lies on the side `side` of face `f`'s surface: a ball there cuts
/// the edge it rounds, one on the other side fills it.
pub(crate) fn solid_on(body: &Brep, f: FaceId, side: Side) -> bool {
    let side = match side {
        Side::Front => FaceSide::Front,
        Side::Back => FaceSide::Back,
    };
    body.face(f)
        .is_some_and(|face| face.shell(side).region().is_solid())
}

/// The edge `e` read at `t`.
pub(crate) fn read(
    body: &Brep,
    e: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = match fins.as_slice() {
        [a, b] if a.face != b.face => [*a, *b],
        _ => return Err(TraceError::NotTwoFaces { edge: e }),
    };
    let (curve, _) = curve_of(body, e)?;
    let jet = curve.jet::<1>(t, Approach::Above);
    let (p, tangent) = (jet.point, jet.d[0]);
    let tangent = tangent / tangent.length();
    let mut uv = [Point2::ORIGIN; 2];
    let mut n = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut into = n;
    for (k, fin) in [f0, f1].iter().enumerate() {
        let face = body
            .face(fin.face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?;
        let s = face.surface();
        let no_foot = TraceError::NoFoot {
            edge: e,
            face: fin.face,
        };
        budget.charge(1)?;
        // a spent budget or a stop is that, not a missing foot
        let foot = match s.invert(p, None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Err(no_foot),
        };
        let j = s.jet::<1>(foot, ABOVE);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            return Err(no_foot);
        };
        let nat = su.cross(sv);
        let len = nat.length();
        let nat = if len > 0.0 && len.is_finite() {
            nat / len
        } else {
            // where the partials' cross product vanishes, a sphere's pole (one rim edge ending
            // at a pole, row PF1624), the surface's own normal there
            s.normal(foot, ABOVE).ok_or(no_foot)?.as_vec()
        };
        let run = if fin.sense == Sense::Forward {
            tangent
        } else {
            -tangent
        };
        let w = nat.cross(run);
        if let (Some(u), Some(nk), Some(ik)) = (uv.get_mut(k), n.get_mut(k), into.get_mut(k)) {
            *u = foot;
            *nk = nat;
            *ik = w / w.length();
        }
    }
    Ok(Reading {
        p,
        faces: [f0.face, f1.face],
        uv,
        n,
        into,
    })
}

/// The normal curvature vector `kappa n` of `s` at `uv` in the unit tangent direction `b`.
pub(crate) fn curvature_vector(s: &Surface, uv: Point2, b: Vec3) -> Option<Vec3> {
    let j = s.jet::<2>(uv, ABOVE);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
    let n = su.cross(sv);
    let n = n / n.length();
    // b = alpha su + beta sv, by the first fundamental form
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (bu, bv) = (b.dot(su), b.dot(sv));
    let det = e * g - f * f;
    let alpha = (g * bu - f * bv) / det;
    let beta = (e * bv - f * bu) / det;
    let second =
        alpha * alpha * suu.dot(n) + 2.0 * alpha * beta * suv.dot(n) + beta * beta * svv.dot(n);
    let first = alpha * alpha * e + 2.0 * alpha * beta * f + beta * beta * g;
    let k = second / first;
    k.is_finite().then_some(n * k)
}

/// Whether side edge `edge`'s crease is one a round reaching `reach` from it does not
/// resolve at each of the edge's parameters `at`: its faces are not both flat (planes, or
/// NURBS proved planar, [`crate::join_gap::flat_walls`]: two planes meet on their exact line,
/// and the rounds beside it turn on their exact planar mitre however slight the fold, the
/// 12-07 `PF1613` ruling, option (c)), and at every parameter read they run on into each
/// other with both first-order sines, certified to their rounding from the reading's unit
/// vectors, below [`crate::join_gap::behind`]`(reach, zone, TANGENCY_TOL)`: #16627's
/// first-order angle held to the zone rather than the Join's twice it. Turned by that angle
/// about the crease, a point within `reach` of it moves by at most the zone, so the balls and
/// sections on either face, continued over the crease, stand within the zone of each other,
/// one place, which a Full check holds every edge to. `reach` is the caller's: at least the
/// distance from the crease of every ball centre and section point it places there, plus the
/// largest offset (the contact moves with the turned normal too), from the real offsets and
/// setbacks ([`crate::join_gap::reach_at`]), never the size's scale alone. A crease the bound
/// leaves undecided is not unseen, nor one whose fold changes sign between the parameters
/// read (its faces cross each other on the edge). Read only of side edges, the edges a round's rails cross or
/// run beside; a blended edge is read to [`ROUNDING`] ([`decide_sides`]), so no round that
/// builds refuses as smooth (12-10 ruling). Row `PF2725`: a groove's wall profile whose line
/// and arc meet within `4e-8` rad, read sharp past [`ROUNDING`], put a side edge's Join where
/// the rails cross a seam the pin reads smooth (its `EFF_ZERO_SQRT`).
///
/// `share`: the bound is split between this crease and the other creases of its faces whose
/// rounds' sections meet this one's ([`share`]), each held to `1 / share` of the angle, so
/// that their turns together move a point within the reach by at most the zone (third
/// review: two creases each just under the whole bound, a short wall apart, added up).
///
/// # Errors
///
/// A spent budget or a stop (an edge that does not read is not read unseen).
pub(crate) fn unseen_at(
    body: &Brep,
    edge: EdgeId,
    at: &[f64],
    reach: f64,
    share: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let zone = body.resolution().zone().mm();
    let angle = crate::join_gap::behind(reach, zone, TANGENCY_TOL) / share;
    let most = fmath::sin(angle) * (1.0 - gamma(4));
    let rounding = scx_num::certified::dot_error(
        scx_num::certified::unit_error(),
        scx_num::certified::unit_error(),
    );
    if !(reach > 0.0 && share >= 1.0 && most > rounding) || at.is_empty() {
        return Ok(false);
    }
    // the fold's sign where it shows past the rounding: faces whose fold changes sign along
    // the edge cross each other there, a crease the rounds' sections do not continue over
    let mut sign = 0.0;
    for &t in at {
        // an edge that does not read there is not read unseen: it is read as before
        let r = match read(body, edge, t, budget, stop) {
            Ok(r) => r,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => return Ok(false),
        };
        let [n0, n1] = r.n;
        let [b0, b1] = r.into;
        let first = [b1.dot(n0), b0.dot(n1)];
        if !(b0.dot(b1) <= 0.0 && first.iter().all(|x| x.abs() + rounding < most)) {
            return Ok(false);
        }
        if let Some(&f) = first.first()
            && f.abs() > rounding
        {
            if sign * f < 0.0 {
                return Ok(false);
            }
            sign = f.signum();
        }
    }
    // the faces' surfaces last: a NURBS face's plane is proved only for a crease that reads
    // unseen
    match crate::join_gap::flat_walls(body, edge, budget, stop) {
        Ok(flat) => Ok(!flat),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(false),
    }
}

/// The parameters of `edge` a crease is read at along its whole length: both ends and the
/// pin's `IsTangentSector` samples ([`crate::join_gap::joins_across`]'s).
///
/// # Errors
///
/// [`curve_of`]'s.
pub(crate) fn along(body: &Brep, edge: EdgeId) -> Result<Vec<f64>, TraceError> {
    let (_, [lo, hi]) = curve_of(body, edge)?;
    let mut at = vec![lo, hi];
    at.extend(crate::join_gap::SAMPLES.iter().map(|s| lo + s * (hi - lo)));
    Ok(at)
}

/// The most other creases [`share`] splits the bound between; past it the crease is read
/// as before.
const MOST_SHARED: usize = 4;

/// How many ways the unseen bound of side edge `edge`'s crease is split where a round meets
/// it at `at` with reach `reach` (row `PF2725`, the third and fourth reviews): the square of
/// the count of creases near, it and the others found by walking from its faces across
/// creases: every edge of a face walked whose box (grown by its records and the resolution)
/// comes within twice the reach of `at` is near, as that crease's own rounds reach as far from it, so their
/// sections and this one's may meet and the turns add. A near edge whose faces run on into
/// each other at its middle within the whole bound ([`unseen_at`]) is a crease, counted, and
/// its other face walked in turn, so a chain of short walls counts every crease along it, not
/// only the two on this crease's faces (fourth review: walls `1e-3` long, each crease a third
/// of the bound, built bodies Full left undecided, and refused where main built). The bound is
/// split by the count of creases squared: a Join's section stands within the reach of its own
/// crease and within three reaches of any other near, so the `n` turns move it by at most
/// `(3n - 2) / w` of the zone, and `n^2 >= 3n - 2` (row `PF2877`, the proof in research 88;
/// three creases of radius-1 rounds, each 0.3 of the bound, so within a split by the count,
/// still refused `SsiPair` or left a torus pair undecided where main is clean). The edges at
/// this crease's own vertices are read too: creases meeting at one vertex each count the
/// others (row `PF2877`). Any other near edge is a corner: it must end at a vertex of this crease or of a crease counted (the
/// rounded edges, a thin plate's floor), each crease's own corner. Each crease must itself read
/// unseen with the bound split as many ways, along its whole length ([`along`]), so the turns
/// together stay within the zone. `None` (read as before, by [`ROUNDING`]) where an edge has
/// no box or does not read, more than [`MOST_SHARED`] others are near, a corner ends at no
/// crease, or a crease does not read unseen so split.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn share(
    body: &Brep,
    edge: EdgeId,
    at: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let near = 2.0 * reach * (1.0 + gamma(4));
    let Some(point) = scx_num::extent3d::Extent3d::from_point(at) else {
        return Ok(None);
    };
    if !near.is_finite() {
        return Ok(None);
    }
    // the creases found, `edge` first, and the vertices they end at
    let mut creases: Vec<EdgeId> = vec![edge];
    let own = [e.start().id(), e.end().id()];
    let mut ends: Vec<VertexId> = own.to_vec();
    let mut corners: Vec<[VertexId; 2]> = Vec::new();
    let mut seen: Vec<EdgeId> = vec![edge];
    let mut walked: Vec<FaceId> = Vec::new();
    let mut next = 0;
    while let Some(&c) = creases.get(next) {
        next += 1;
        let Some(crease) = body.edge(c) else {
            return Ok(None);
        };
        // the edges of the crease's faces not walked yet, and for `edge` itself every edge
        // at its own vertices too: creases meeting at one vertex (a valence of four or more)
        // turn about the same point, so each counts the others (row PF2877)
        let mut listed: Vec<scx_brep::Edge<'_>> = Vec::new();
        for f in crease.fins() {
            if walked.contains(&f.face) {
                continue;
            }
            walked.push(f.face);
            let Some(face) = body.face(f.face) else {
                return Ok(None);
            };
            listed.extend(face.uses().map(scx_brep::Use::edge));
        }
        if c == edge {
            for v in [e.start(), e.end()] {
                listed.extend(v.edges());
            }
        }
        for o in listed {
            if seen.contains(&o.id()) {
                continue;
            }
            seen.push(o.id());
            let pair = [o.start().id(), o.end().id()];
            let at_own = pair.iter().any(|v| own.contains(v));
            match o.bounding_box() {
                Some(b) if b.min_distance(&point) * (1.0 - gamma(4)) > near => continue,
                Some(_) => {}
                None => return Ok(None),
            }
            let Ok((_, [lo, hi])) = curve_of(body, o.id()) else {
                return Ok(None);
            };
            if unseen_at(body, o.id(), &[0.5 * (lo + hi)], reach, 1.0, budget, stop)? {
                creases.push(o.id());
                ends.extend(pair);
                if creases.len() > MOST_SHARED + 1 {
                    return Ok(None);
                }
            } else if !at_own {
                // `edge`'s own corner (the rounded edges at its ends) is not read as one
                corners.push(pair);
            }
        }
    }
    if !corners
        .iter()
        .all(|pair| pair.iter().any(|v| ends.contains(v)))
    {
        return Ok(None);
    }
    // a Join's section turns with each crease near: by `reach` times its fold at its own,
    // and at most three reaches from any other (near is within twice the reach of `at`), so
    // the n creases move it by `(3n - 2)` folds' worth; split by `n^2`, which is at least
    // that as `(n - 1)(n - 2) >= 0`, they move it by at most the zone (row PF2877, research
    // 88 "PF2876-PF2878 as built")
    #[allow(clippy::cast_precision_loss)]
    let ways = (creases.len() * creases.len()) as f64;
    for &o in creases.iter().skip(1) {
        let Ok(at) = along(body, o) else {
            return Ok(None);
        };
        if !unseen_at(body, o, &at, reach, ways, budget, stop)? {
            return Ok(None);
        }
    }
    Ok(Some(ways))
}

/// Whether edge `e`, read as `r`, is a round's own contact with the face it was rolled on: one
/// of its faces is a blend tangent to its supports (any section but the chord), the edge's
/// pcurve there is the row of one support's feet (`v = 0` or `1` of the blend's net, the
/// surface's own `v` run back where it is flipped), and the other face lies on that support's
/// very surface ([`carried`]). By the blend's definition the two are then tangent all along the edge: the
/// angle its net and that surface show there (row `PF6367`: `4e-9` to `2e-7` rad, its sign
/// turning along the seam) is the net's fit, not a crease, whatever its size. `false` where any
/// of that does not hold, and the edge is read as before.
fn rolled_along(body: &Brep, e: EdgeId, r: &Reading) -> bool {
    let [f0, f1] = r.faces.map(|f| body.face(f));
    let (Some(f0), Some(f1)) = (f0, f1) else {
        return false;
    };
    let along = |round: scx_brep::Face<'_>, other: scx_brep::Face<'_>, at: Point2| {
        let Surface::Procedural(p) = round.surface() else {
            return false;
        };
        let Definition::Blend(b) = p.definition() else {
            return false;
        };
        let blend = b.base().blend();
        // nor is one held on an edge tangent there
        if blend.section() == Section::Chord || !blend.two_sided() {
            return false;
        }
        let mut uses = round.uses().filter(|u| u.edge().id() == e);
        let (Some(u), None) = (uses.next(), uses.next()) else {
            return false;
        };
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return false;
        };
        let Some((1, v)) = crate::leave::iso::iso_of(curve) else {
            return false;
        };
        let [_, flipped] = b.flip();
        let row = if flipped { -v } else { v };
        let [s0, s1] = blend.supports();
        let support = if row == 0.0 {
            s0
        } else if row == 1.0 {
            s1
        } else {
            return false;
        };
        if *b.place() == Affine::IDENTITY {
            carried(other.surface(), support.surface(), at)
        } else {
            support
                .surface()
                .transformed(b.place())
                .is_ok_and(|(s, _)| carried(other.surface(), &s, at))
        }
    };
    along(f0, f1, r.uv[1]) || along(f1, f0, r.uv[0])
}

/// Whether `support` is the surface `own`, or `own` carried past its domain by its definition
/// ([`scx_surface::extend`], as a trace runs a sweep's wall on past an open end, row `PF5521`),
/// or a spline wall run on by its ruled extension ([`crate::trace::ruled_over`], row `PF6126`: a
/// loft's side beside its rounded seam, whose contact showed `6e-8` rad and was read a crease):
/// the same surface on `own`'s domain. The two are first compared at `at`, a point of that
/// domain, where the carried surface is `own` bit for bit. Or a cylinder or cone whose parameters
/// begin at another angle ([`turned_about`]), which moves every point of the chart and none of the
/// surface.
fn carried(own: &Surface, support: &Surface, at: Point2) -> bool {
    if own == support || turned_about(own, support) {
        return true;
    }
    if own.point(at) != support.point(at) {
        return false;
    }
    match (own, support) {
        (Surface::Procedural(_), Surface::Procedural(_)) => {
            let d = support.domain();
            let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (d.u, d.v) else {
                return false;
            };
            scx_surface::extend(own, Extent2d::from_intervals(u, v))
                .is_ok_and(|x| x.surface == *support)
        }
        // perf: the wall run on once more, only where a contact's crease shows past rounding
        (Surface::Nurbs(n), Surface::Nurbs(s)) => {
            crate::trace::ruled_over(n, s.domain()).is_ok_and(|x| x == **s)
        }
        _ => false,
    }
}

/// Whether the two are one cylinder or one cone, bit for bit but for the direction their angle is
/// measured from: a round between two walls takes a wall with the seam turned out of its way
/// ([`crate::blend_between`]), so its contact with the wall's own face showed `2e-9` rad and was
/// read a crease.
fn turned_about(a: &Surface, b: &Surface) -> bool {
    let axis = |a: &Frame, b: &Frame| a.origin() == b.origin() && a.z() == b.z();
    match (a, b) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            axis(a.frame(), b.frame()) && a.radius() == b.radius() && a.sense() == b.sense()
        }
        (Surface::Cone(a), Surface::Cone(b)) => {
            axis(a.frame(), b.frame())
                && a.radius() == b.radius()
                && a.half_angle().to_bits() == b.half_angle().to_bits()
                && a.sense() == b.sense()
        }
        _ => false,
    }
}

/// The side of each face's surface the ball lies on, from the reading (the knife-edge
/// rule; pin `sector_sides`): to first order, the side of surface `i` the other face runs
/// into, `sign(b_(1-i) . n_i)`; where that does not show and the faces run on into each
/// other (`b_0 . b_1 <= 0`) the edge is smooth, as it is whatever its reading where a round
/// meets the face it was rolled on ([`rolled_along`]); where they fold back onto each other (a
/// cusp) the second order decides, `sign((k_(1-i) n_(1-i) - k_i n_i) . n_i)` for the
/// normal curvature vectors, and faces that agree there osculate. `size` scales the
/// second-order test.
///
/// With the sides, at a cusp, the faces' curvature gap across the edge (`1/mm`, the lesser of
/// the two second-order parts): the faces part as `gap s^2 / 2` at a distance `s` back from
/// the edge, which places a ball in the cusp ([`crate::trace`]).
pub(crate) fn decide_sides(
    body: &Brep,
    e: EdgeId,
    r: &Reading,
    size: f64,
) -> Result<([Side; 2], Option<f64>), TraceError> {
    let [n0, n1] = r.n;
    let [b0, b1] = r.into;
    let first = [b1.dot(n0), b0.dot(n1)];
    let side = |x: f64| if x > 0.0 { Side::Front } else { Side::Back };
    if first.iter().all(|x| x.abs() >= ROUNDING) && !rolled_along(body, e, r) {
        return Ok((first.map(side), None));
    }
    if b0.dot(b1) <= 0.0 {
        return Err(TraceError::Smooth { edge: e });
    }
    let mut kn = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (k, (face, (uv, b))) in r.faces.iter().zip(r.uv.iter().zip(r.into)).enumerate() {
        let s = body
            .face(*face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        let v = curvature_vector(s, *uv, b).ok_or(TraceError::NoFoot {
            edge: e,
            face: *face,
        })?;
        if let Some(slot) = kn.get_mut(k) {
            *slot = v;
        }
    }
    let [k0, k1] = kn;
    let parts = [(k1 - k0).dot(n0), (k0 - k1).dot(n1)];
    if parts
        .iter()
        .any(|x| x.abs() * size < ROUNDING || x.is_nan())
    {
        return Err(TraceError::Osculating { edge: e });
    }
    let gap = parts[0].abs().min(parts[1].abs());
    Ok((parts.map(side), Some(gap)))
}

/// The side of each of `edge`'s two faces (in the order of its fins) a ball of radius
/// `size` rounding the edge lies on, decided at the edge's middle (the knife-edge rule:
/// first order, else the cusp's second order).
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`], [`TraceError::NotTwoFaces`],
/// [`TraceError::NoFoot`], [`TraceError::Smooth`] where the faces continue each other,
/// [`TraceError::Osculating`] where a cusp's faces agree to second order, and the budget's
/// and stop's causes.
pub fn sides(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Side; 2], TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let r = read(body, edge, 0.5 * (a + b), budget, stop)?;
    decide_sides(body, edge, &r, size).map(|(s, _)| s)
}

/// [`sides`] of a side edge beside or across a round (not one it rounds): also
/// [`TraceError::Smooth`] where `across` names the parameters the round meets it at and its
/// reach there and how many ways its bound is split ([`share`]), and the crease is one the
/// round does not resolve at each of them ([`unseen_at`]).
///
/// # Errors
///
/// As [`sides`].
pub(crate) fn sides_across(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    across: Option<(&[f64], f64, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Side; 2], TraceError> {
    if let Some((at, reach, ways)) = across
        && unseen_at(body, edge, at, reach, ways, budget, stop)?
    {
        return Err(TraceError::Smooth { edge });
    }
    sides(body, edge, size, budget, stop)
}

/// Whether the two faces of `edge` fold back onto each other at its middle, the angle between them
/// under a right one, and their sides are read ([`sides`]): a knife edge, past which neither face
/// goes on. `false` for faces that run on into each other however slight the crease, and for a smooth
/// seam. Row `PF9482`: a bore's wall and the side of the box it touches fold back; a groove's hollow
/// floor and the ramp it runs on into do not, and a ball rolls on over that joint.
///
/// # Errors
///
/// A spent budget or a stop (an edge that does not read is no knife edge).
pub(crate) fn folds_back(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Ok((_, [a, b])) = curve_of(body, edge) else {
        return Ok(false);
    };
    match read(body, edge, 0.5 * (a + b), budget, stop) {
        Ok(r) => {
            let [b0, b1] = r.into;
            Ok(b0.dot(b1) > ROUNDING && decide_sides(body, edge, &r, size).is_ok())
        }
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(false),
    }
}

/// The parts [`sides_along`] reads an edge in: 17 readings, both ends and 15 between.
const ALONG: u32 = 16;

/// [`sides`] where they are the same at all 17 readings along `edge`, both ends and 15 between;
/// `None` where they differ, or the faces continue each other or fold onto each other at one of
/// them. **This proves nothing between the readings**, and must not be used to choose the side
/// the material is on: it serves only to put off a judgement that is made again after the build
/// ([`crate::runout::takes_away`]).
///
/// # Errors
///
/// As [`sides`], but [`TraceError::Smooth`] and [`TraceError::Osculating`], which answer.
pub(crate) fn sides_along(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Side; 2]>, TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let mut all = None;
    for i in 0..=ALONG {
        let t = if i == ALONG {
            b
        } else {
            a + (b - a) * f64::from(i) / f64::from(ALONG)
        };
        let r = read(body, edge, t, budget, stop)?;
        let here = match decide_sides(body, edge, &r, size) {
            Ok((here, None)) => here,
            Ok((_, Some(_))) | Err(TraceError::Smooth { .. } | TraceError::Osculating { .. }) => {
                return Ok(None);
            }
            Err(e) => return Err(e),
        };
        if all.is_some_and(|s| s != here) {
            return Ok(None);
        }
        all = Some(here);
    }
    Ok(all)
}

/// Whether `edge`'s two faces meet tangentially at its middle, running on into each other
/// (a smooth seam) or folding back onto each other (a cusp): either way a rail crossing the
/// edge meets the face across in a double root ([`crate::leave`]'s fence). `size` is as
/// [`sides_across`]': `edge` is a side edge the rail crosses, read smooth where its crease is
/// one the round does not resolve.
///
/// # Errors
///
/// As [`sides`], but [`TraceError::Smooth`] and [`TraceError::Osculating`], which answer.
pub(crate) fn tangent(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let r = read(body, edge, 0.5 * (a + b), budget, stop)?;
    match decide_sides(body, edge, &r, size) {
        Ok((_, gap)) => Ok(gap.is_some()),
        Err(TraceError::Smooth { .. } | TraceError::Osculating { .. }) => Ok(true),
        Err(e) => Err(e),
    }
}

/// Row `PF5771`: whether `edge`'s two faces continue each other at its parameter `t`, a
/// smooth seam with no crease there (the knife-edge rule's [`TraceError::Smooth`],
/// [`decide_sides`]): read where a rail crosses the edge, not at its middle (t2 1218zzFY). A
/// cusp, its faces folded back onto each other, is not one, whether its second order is
/// resolved (a knife edge, t2 1218zzGM) or not; nor is a crease.
///
/// # Errors
///
/// As [`sides`], but [`TraceError::Smooth`] and [`TraceError::Osculating`], which answer.
pub(crate) fn smooth_at(
    body: &Brep,
    edge: EdgeId,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let r = read(body, edge, t, budget, stop)?;
    match decide_sides(body, edge, &r, 1.0) {
        Err(TraceError::Smooth { .. }) => Ok(true),
        Ok(_) | Err(TraceError::Osculating { .. }) => Ok(false),
        Err(e) => Err(e),
    }
}

/// [`smooth_at`] `edge`'s middle.
pub(crate) fn smooth_seam(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    smooth_at(body, edge, 0.5 * (a + b), budget, stop)
}

/// Where [`fades`] reads the sides away from the edge's middle: the eighths of the edge's
/// interval, its ends left out (the pin's `FADE_SAMPLES`).
const FADE_SAMPLES: [f64; 6] = [0.125, 0.25, 0.375, 0.625, 0.75, 0.875];

/// [`decide_sides`] at one point of an edge, for [`fades`] (the pin's `SectorAt`).
enum Sector {
    /// Each face's side.
    Sides([Side; 2]),
    /// No sides: the faces continue each other or osculate at the point.
    Touch(Point3),
    /// The reading fails (no foot or normal).
    Failed,
}

/// The [`Sector`] of `edge` at its parameter `t`.
fn sector_at(
    body: &Brep,
    edge: EdgeId,
    t: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sector, TraceError> {
    let r = match read(body, edge, t, budget, stop) {
        Ok(r) => r,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Err(_) => return Ok(Sector::Failed),
    };
    Ok(match decide_sides(body, edge, &r, size) {
        Ok((sides, _)) => Sector::Sides(sides),
        Err(TraceError::Smooth { .. } | TraceError::Osculating { .. }) => Sector::Touch(r.p),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Err(_) => Sector::Failed,
    })
}

/// Whether a round of `size` along `edge` fades to nothing at the edge's middle: the middle
/// shows no sides (the faces continue each other or osculate there, [`TraceError::Smooth`]
/// or [`TraceError::Osculating`]), and the faces meet at an angle at the edge's eighths
/// ([`FADE_SAMPLES`]), on one side wherever they do (the pin's `sector_fades`, #22694,
/// #12047). The middle's point where it fades; `None` where the middle shows sides, the
/// faces touch at every eighth, the sides change, or a reading fails, as the middle's cause
/// refuses it. The eighths are the pin's sampled reading: they name the refusal, and never
/// let a round build.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`], a spent budget or a stop.
pub(crate) fn fades(
    body: &Brep,
    edge: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let Sector::Touch(middle) = sector_at(body, edge, 0.5 * (a + b), size, budget, stop)? else {
        return Ok(None);
    };
    let mut found: Option<[Side; 2]> = None;
    for s in FADE_SAMPLES {
        match sector_at(body, edge, a + s * (b - a), size, budget, stop)? {
            Sector::Sides(sides) => match found {
                Some(seen) if seen != sides => return Ok(None),
                _ => found = Some(sides),
            },
            Sector::Failed => return Ok(None),
            Sector::Touch(_) => {}
        }
    }
    Ok(found.map(|_| middle))
}

/// Whether a held chamfer's chain bends in the section (rows `PF4992`, `PF5145`): where the
/// faces of some link are not proved straight in the plane square to its edge all along it
/// ([`crate::chamfer_section::held_from_edge`]), a chamfer held at every station along the
/// chain is held from the edge on every link, so the links' sections are one law where a rail
/// crosses a smooth seam at a joint.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum ChainBend {
    /// Every link's faces are proved straight: setbacks and the edge hold the same feet.
    Straight,
    /// Some link's face bends, or is not proved straight.
    Bends,
    /// Some link's face bends (or is not proved straight) and the chain's planar wedges differ (`conflicting` on its
    /// other links): the whole chain is held.
    BendsConflicting,
}

/// Each link's middle reading and, where it reads, the wedge a chamfer along the chain is
/// measured at (research 80 `BL54a`, the pin's chain wedge). The sizes are turned into
/// fixed offsets once, at that wedge; on curved faces they then hold only where it was
/// measured, which is the definition the curved-support truths take (80 "BL54 as built").
///
/// A link between two planes keeps its own wedge, which holds all along it. Any other
/// link takes the wedge of the chain's links between planes (the planar anchor), so its
/// offsets meet theirs; where two of those differ past an angle's rounding, no one pair of
/// offsets keeps the sizes on both, and the link keeps its own wedge with `conflicting`
/// set. With no planar link it takes the narrowest wedge at the links' middles, whose
/// offsets are the smallest, so no setback lies much past the size asked. A link whose
/// middle reads as a cusp (no wedge) or does not read takes no part; its run meets its
/// own refusal or cusp rule.
#[allow(clippy::struct_excessive_bools)] // independent readings of one link
#[derive(Clone, Copy)]
pub(crate) struct Measured {
    /// The link's edge read at its parameter middle, or why it does not read.
    pub(crate) reading: Result<Reading, TraceError>,
    /// The wedge its chamfer is measured at, radians, where it has one.
    pub(crate) wedge: Option<f64>,
    /// The chain's planar wedges differ: the link keeps its own.
    pub(crate) conflicting: bool,
    /// A closed chain with no link between planes whose links' own wedges take offsets
    /// apart past the tolerance (pin #30528, `two_offsets::unanchored_chain_offsets_vary`):
    /// the link keeps its own wedge, and equal setbacks are held at every station
    /// ([`crate::wedge::unfold`]).
    pub(crate) varies: bool,
    /// The chain's sizes may be held at every station where it varies or conflicts (the
    /// pin's `equal_chamfer`, #34313, row PF5512): equal setbacks, or two that differ whose
    /// offsets are both positive at every link's own wedge ([`crate::wedge::unfold`]).
    pub(crate) holds: bool,
    /// Both its faces are planes.
    pub(crate) between_planes: bool,
    /// Whether a face of some link of the chain bends in the plane square to its edge, or is
    /// not proved straight there, and whether the chain's planar wedges conflict (rows `PF4992`,
    /// `PF5145`).
    pub(crate) chain_bend: ChainBend,
    /// Its chamfer measured on its faces' curves, where its chain takes that (row `PF2094`,
    /// [`crate::chamfer_section::on_chain`]); `None` from [`measure_chain`].
    pub(crate) curved: Option<crate::chamfer_section::Curved>,
}

/// [`Measured`] for each of `chain`'s links in order, for a ball of size `size` (mm, the
/// knife-edge rule's scale). One reading per link, which its run then reuses.
///
/// The wedge is read once per split run ([`split_runs`], row `PF2971`): links that only a
/// seam's vertex parts are one rim, and the chamfer's truth is that rim's, so the run is read
/// at its own middle ([`run_middle`]), not at each link's, which the seam places (docs/12
/// `chamfer-wedge-at-link-middle`; the pin reads each link at its middle). A run of one link
/// is read at the link's middle, as before. A run that ends where its faces meet tangentially
/// is read at its middle too (row `PF5162`): one reading for every run.
pub(crate) fn measure_chain(
    body: &Brep,
    chain: &Chain,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Vec<Measured> {
    // each link's reading at its middle and, where it has one, its run's wedge and whether
    // between planes
    type Own = (Result<Reading, TraceError>, Option<(f64, bool)>);
    // a reading's wedge, where it has one, and whether its faces are both planes
    let wedge_of = |e: EdgeId, r: &Reading| -> Option<(f64, bool)> {
        let (_, cusp) = decide_sides(body, e, r, size).ok()?;
        if cusp.is_some() {
            return None;
        }
        let [b0, b1] = r.into;
        let w = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
        let planes = r.faces.iter().all(|f| {
            body.face(*f)
                .is_some_and(|face| matches!(face.surface(), Surface::Plane(_)))
        });
        Some((w, planes))
    };
    let links = chain.links();
    let mut own: Vec<Own> = links
        .iter()
        .map(|link| {
            // a pair is read on the edge its own middle lies on
            let (e, t) = match link.along(body).and_then(|e| e.middle(body)) {
                Ok(at) => at,
                Err(cause) => return (Err(cause), None),
            };
            let reading = read(body, e, t, budget, stop);
            let wedge = reading.as_ref().ok().and_then(|r| wedge_of(e, r));
            (reading, wedge)
        })
        .collect();
    for run in split_runs(body, chain) {
        if run.len() < 2 {
            continue;
        }
        let (wedge, fatal) =
            match run_middle(body, links, &run).map(|(e, t)| (e, read(body, e, t, budget, stop))) {
                Some((e, Ok(r))) => (wedge_of(e, &r), None),
                // a stop or a spent budget is the run's links' reading: their measurement passes
                // it on, not a run read as if it had no wedge (row PF5799, t2 1218zzGA)
                Some((_, Err(cause @ (TraceError::Exhausted(_) | TraceError::Stopped)))) => {
                    (None, Some(cause))
                }
                _ => (None, None),
            };
        for k in run {
            if let Some(slot) = own.get_mut(k) {
                slot.1 = wedge;
                if let Some(cause) = fatal {
                    slot.0 = Err(cause);
                }
            }
        }
    }
    let mut anchor: Option<f64> = None;
    let mut conflict = false;
    let mut narrowest = f64::INFINITY;
    for (w, planes) in own.iter().filter_map(|(_, w)| *w) {
        narrowest = narrowest.min(w);
        if planes {
            // the rounding of an angle measured from two unit vectors
            let room = 64.0 * f64::EPSILON / fmath::sin(w);
            match anchor {
                Some(a) if (a - w).abs() > room => conflict = true,
                Some(_) => {}
                None => anchor = Some(w),
            }
        }
    }
    // chosen from the links' faces and edges, not from their readings: a reading a stop or a
    // spent budget cut short says nothing of the law (row PF5145, t2 1221zzTB)
    let chain_bends = links
        .iter()
        .flat_map(|link| link.pieces().iter())
        .any(|e| crate::chamfer_section::held_from_edge(body, e));
    let chain_bend = match (chain_bends, conflict) {
        (false, _) => ChainBend::Straight,
        (true, false) => ChainBend::Bends,
        (true, true) => ChainBend::BendsConflicting,
    };
    own.into_iter()
        .map(|(reading, w)| {
            let (wedge, conflicting) = match w {
                None => (None, false),
                Some((w, true)) => (Some(w), false),
                Some((w, false)) if conflict => (Some(w), true),
                Some(_) => (Some(anchor.unwrap_or(narrowest)), false),
            };
            Measured {
                reading,
                wedge,
                conflicting,
                varies: false,
                holds: false,
                between_planes: matches!(w, Some((_, true))),
                chain_bend,
                curved: None,
            }
        })
        .collect()
}

/// `chain`'s links grouped into split runs, in order (row `PF2971`): each run holds the
/// links joined to the one before only by a split, a vertex where the next link carries the
/// same curve on between the same two faces past a seam's end or a bare vertex
/// ([`seam_step`]'s join, as [`side_chain`] steps across it). On a closed chain the last
/// link's run carries on into the first's, and a closed chain that is all one run (a ring
/// split only by seams, as a sphere's and a cylinder's intersection loop) keeps one run per
/// link: it has no middle of its own.
pub(crate) fn split_runs(body: &Brep, chain: &Chain) -> Vec<Vec<usize>> {
    let links = chain.links();
    let joined = |k: usize, next: usize| -> bool {
        let (Some(a), Some(b)) = (links.get(k), links.get(next)) else {
            return false;
        };
        let Ok(v) = a.end_vertex(body, true) else {
            return false;
        };
        matches!(seam_step(body, a.end_piece(true), v, true), Ok(Some(s)) if b.covers(s.next))
    };
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for k in 0..links.len() {
        match runs.last_mut() {
            Some(run) if k > 0 && joined(k - 1, k) => run.push(k),
            _ => runs.push(vec![k]),
        }
    }
    if chain.is_closed() && joined(links.len() - 1, 0) {
        if runs.len() == 1 {
            // a ring that only splits part: a run with no ends, so no middle of its own. Its
            // links keep their own readings, and the closed chain's own rules (pin #25530's
            // narrowest station, #30528) measure it, as the pin does
            return (0..links.len()).map(|k| vec![k]).collect();
        }
        let first = runs.remove(0);
        if let Some(last) = runs.last_mut() {
            last.extend(first);
        }
    }
    runs
}

/// The middle of split run `run` (link indices of `links`, in chain order): the edge it lies
/// on and its parameter there. Where the run's links share one curve, its parameter middle
/// (the run's span in the curve's own parameter halved), which is the unsplit edge's middle;
/// else its arc-length middle, from each link's length ([`Curve::length_bracket`] to the
/// edge's accuracy) and the parameter at the rest of the half along the link it falls on
/// ([`Curve::parameter_at_length`]). `None` where a curve, a length or the parameter does not
/// read.
fn run_middle(body: &Brep, links: &[Link], run: &[usize]) -> Option<(EdgeId, f64)> {
    let mut parts = Vec::with_capacity(run.len());
    for &k in run {
        let link = links.get(k)?;
        // every piece in the chain's order, each over its own interval
        for e in link.pieces().iter() {
            let (curve, [a, b]) = curve_of(body, e).ok()?;
            let width = accuracy(body, body.edge(e)?);
            parts.push(((link, e), curve, a, b, width));
        }
    }
    let (_, first, ..) = parts.first()?;
    let shared = parts.iter().all(|(_, c, ..)| c == first);
    let span = |c: &Curve, a: f64, b: f64, width: f64| -> Option<f64> {
        if shared {
            return Some(b - a);
        }
        let range = Extent1d::new(a, b)?;
        let bracket = c.length_bracket(range, width).ok()?;
        Some(0.5 * (bracket.lower + bracket.upper))
    };
    let mut spans = Vec::with_capacity(parts.len());
    for (_, c, a, b, width) in &parts {
        spans.push(span(c, *a, *b, *width)?);
    }
    let half = 0.5 * spans.iter().sum::<f64>();
    let mut before = 0.0;
    for (((link, e), c, a, b, width), s) in parts.iter().zip(&spans) {
        if before + s < half {
            before += s;
            continue;
        }
        let rest = (half - before).clamp(0.0, *s);
        let t = if shared {
            if link.is_forward() {
                a + rest
            } else {
                b - rest
            }
        } else {
            let range = Extent1d::new(*a, *b)?;
            let (start, length) = if link.is_forward() {
                (*a, rest)
            } else {
                (*b, -rest)
            };
            match c.parameter_at_length(range, start, length, *width).ok()? {
                scx_nurbs::arc_length::AtLength::Reached { param, .. }
                | scx_nurbs::arc_length::AtLength::PastEnd { param, .. } => param,
            }
        };
        return Some((*e, t));
    }
    None
}

/// The most pieces of one curve [`across_seam_vertices`] walks from each end of an asked
/// edge (the pin's `SIDE_EDGE_CHAIN_STEPS`).
pub(crate) const SEAM_STEPS: usize = 64;

/// The most knot spans the curves of a run on across seams may hold together
/// ([`run_on_spans`]): the blend's net certifies one span per spine knot span at about
/// 45M instructions each (measured on the tee's closed saddle, 12-02), so 512 bounds the
/// run on's net near half the pin's whole tee (48G). A finer run (a Boolean's marched
/// intersection, 5758 spans a piece on the tee) is not run on: its End stays refused.
pub(crate) const RUN_ON_SPANS: usize = 512;

/// The knot spans of `edges`' curves over their intervals: one for an analytic curve, one
/// per distinct knot inside the interval plus one for a NURBS curve. Topology and knot
/// reads only.
pub(crate) fn run_on_spans(body: &Brep, edges: &[EdgeId]) -> Result<usize, TraceError> {
    let mut n = 0;
    for &e in edges {
        let (curve, [a, b]) = curve_of(body, e)?;
        n += 1;
        if let Curve::Nurbs(c) = curve {
            let mut last = a;
            for &k in c.knots() {
                if k > last && k < b {
                    n += 1;
                    last = k;
                }
            }
        }
    }
    Ok(n)
}

/// The edge that continues edge `e` across its end `v` where only a seam splits its curve
/// (pin #2864, `side_edgeuse_across_seam_vertex`): `v` holds exactly three edges, `e`, an
/// open edge `n` between `e`'s own two faces that [`runs_on`] from `e` at `v`, and a seam of
/// one of those faces (both its sides on that one face). `None` otherwise, and for a closed
/// `e`.
pub(crate) fn across_seam_vertex(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Result<Option<EdgeId>, TraceError> {
    Ok(seam_step(body, e, v, false)?.map(|s| s.next))
}

/// The edge that continues edge `e` across its end `v` where `e`'s smooth curve is only parted
/// there, not cornered: across a seam's vertex ([`across_seam_vertex`]), or across a bare
/// vertex that holds only `e` and one open edge between `e`'s own two (distinct) faces running
/// on from it (a seam turned off the curve, `seam::lift`, row `PF2218`). The same step the
/// blend's chains take ([`side_chain`]), for a caller that names one smooth edge by its two
/// ends where scx parts it in pieces (scx-rig's picks, row `PF5460`). `None` at a corner, a
/// branch, a vertex of a closed `e`, and where `v` is not `e`'s end.
///
/// # Errors
///
/// [`TraceError::NoEdge`] for an edge `body` does not hold; the tangent test's own causes.
pub fn seam_continuation(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Result<Option<EdgeId>, TraceError> {
    Ok(seam_step(body, e, v, true)?.map(|s| s.next))
}

/// One step of a side edge continued across a seam's vertex ([`across_seam_vertex`]), or
/// across a bare vertex a turned seam left ([`side_chain`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SeamStep {
    /// The seam's vertex the step crosses.
    pub at: VertexId,
    /// The seam that ends there (both its sides on one face); `None` at a bare vertex, where
    /// the seam that split the side edge was turned off it before the blend (row `PF2218`).
    pub seam: Option<EdgeId>,
    /// The edge that continues the one before it across `at`.
    pub next: EdgeId,
}

/// [`across_seam_vertex`] with the seam it crosses. With `bare`, also the edge that continues
/// `e` across a vertex that holds only `e` and that edge, between the same two faces, running
/// on ([`side_chain`]'s steps; row `PF2218`).
fn seam_step(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    bare: bool,
) -> Result<Option<SeamStep>, TraceError> {
    let ea = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    if ea.start().id() == ea.end().id() || (ea.start().id() != v && ea.end().id() != v) {
        return Ok(None);
    }
    let faces =
        |x: EdgeId| -> Option<Vec<FaceId>> { Some(body.edge(x)?.fins().map(|f| f.face).collect()) };
    let Some([f, g]) = faces(e).and_then(|fs| <[FaceId; 2]>::try_from(fs).ok()) else {
        return Ok(None);
    };
    if f == g {
        return Ok(None);
    }
    let Some(vx) = body.vertex(v) else {
        return Ok(None);
    };
    let others: Vec<EdgeId> = vx
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    let (n, seam) = match *others.as_slice() {
        // a bare vertex: the seam that split the side edge was turned off it (`seam::lift`),
        // and the join of its two pieces refused (two fitted curves whose ends differ by a
        // rounding, which an edge with no recorded accuracy cannot take)
        [n] if bare => (n, None),
        [x0, x1] => {
            let one = |x: EdgeId| matches!(faces(x).as_deref(), Some(&[a, b]) if a == b && (a == f || a == g));
            match (one(x0), one(x1)) {
                (true, false) => (x1, Some(x0)),
                (false, true) => (x0, Some(x1)),
                _ => return Ok(None),
            }
        }
        _ => return Ok(None),
    };
    let en = body.edge(n).ok_or(TraceError::NoEdge { edge: n })?;
    let same = faces(n).is_some_and(|fs| fs.len() == 2 && fs.contains(&f) && fs.contains(&g));
    if en.start().id() == en.end().id() || !same {
        return Ok(None);
    }
    Ok(runs_on(body, e, n, v)?.then_some(SeamStep {
        at: v,
        seam,
        next: n,
    }))
}

/// Side edge `e` at a corner's vertex `v` continued from its far end across seams'
/// vertices ([`across_seam_vertex`]), step by step up to [`SEAM_STEPS`] (the pin's
/// `side_edge_chain_to`, the fork's 63c7962, as `calc_rail_int_edgeuse` walks it to find a
/// rail's end past the side edge's far end). A bare vertex between two pieces of the side
/// edge, where a seam turned off before the blend left it (`seam::lift`, row `PF2218`), is
/// stepped across as the pin steps across that seam's vertex. Empty where `e` is closed,
/// does not end at `v`, or its far end is no seam's vertex or bare vertex; the walk stops
/// where it comes back to an edge it took.
pub(crate) fn side_chain(body: &Brep, e: EdgeId, v: VertexId) -> Result<Vec<SeamStep>, TraceError> {
    let ea = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let mut at = match [ea.start().id(), ea.end().id()] {
        [a, b] if a == b => return Ok(Vec::new()),
        [a, b] if a == v => b,
        [a, b] if b == v => a,
        _ => return Ok(Vec::new()),
    };
    let mut steps: Vec<SeamStep> = Vec::new();
    let mut cur = e;
    for _ in 0..SEAM_STEPS {
        let Some(s) = seam_step(body, cur, at, true)? else {
            break;
        };
        if s.next == e || steps.iter().any(|t| t.next == s.next) {
            break;
        }
        let en = body
            .edge(s.next)
            .ok_or(TraceError::NoEdge { edge: s.next })?;
        at = if en.start().id() == at {
            en.end().id()
        } else {
            en.start().id()
        };
        cur = s.next;
        steps.push(s);
    }
    Ok(steps)
}

/// The asked `edges` with, after each, every edge that continues it across a seam's vertex
/// ([`across_seam_vertex`]) from either end, piece by piece up to [`SEAM_STEPS`], each named
/// once and none already in `taken`; `None` where none does. Pin #2864
/// (`fillet_executive::session::runs_on_across_seams`): a seam is the surface's
/// parameterisation, not a feature, so a round never ends at one.
///
/// Every walk is kept, as the pin keeps it: one that stops at a vertex that is not a seam's
/// (the far end of the rest of the curve) moves the round's End there, where the pin ends it
/// too (pin #21938's open shaft flat: a round of 3 on one piece of its side edge runs on into
/// the other, at the pin's volume).
pub(crate) fn across_seam_vertices(
    body: &Brep,
    edges: &[EdgeId],
    taken: &mut std::collections::BTreeSet<EdgeId>,
) -> Result<Option<Vec<EdgeId>>, TraceError> {
    let ends = |e: EdgeId| {
        let e = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        Ok([e.start().id(), e.end().id()])
    };
    run_on(edges, taken, ends, |e, v| across_seam_vertex(body, e, v))
}

/// [`across_seam_vertices`] on any walk: `ends` gives an edge's two ends and `next` the edge
/// that continues one across an end.
pub(crate) fn run_on(
    edges: &[EdgeId],
    taken: &mut std::collections::BTreeSet<EdgeId>,
    ends: impl Fn(EdgeId) -> Result<[VertexId; 2], TraceError>,
    next: impl Fn(EdgeId, VertexId) -> Result<Option<EdgeId>, TraceError>,
) -> Result<Option<Vec<EdgeId>>, TraceError> {
    let mut added = Vec::new();
    for &e in edges {
        for start in ends(e)? {
            let (mut cur, mut at) = (e, start);
            let mut walk = Vec::new();
            for _ in 0..SEAM_STEPS {
                let Some(n) = next(cur, at)? else {
                    break;
                };
                if taken.contains(&n) || walk.contains(&n) {
                    // closed: it came back to the run
                    break;
                }
                walk.push(n);
                let [a, b] = ends(n)?;
                (cur, at) = (n, if a == at { b } else { a });
            }
            taken.extend(walk.iter().copied());
            added.append(&mut walk);
        }
    }
    if added.is_empty() {
        return Ok(None);
    }
    let mut out = edges.to_vec();
    out.extend(added);
    Ok(Some(out))
}

/// What a read of all of `curve` is paid with: an enclosure, and a net's points.
pub(crate) fn read_units(curve: &Curve) -> u64 {
    let points = match curve {
        Curve::Nurbs(n) => n.points().len() as u64 / 16,
        _ => 0,
    };
    scx_curve::enclosure_units(curve) + points
}

/// A share of `interval`, from its start or its `last` end, over which all of `curve` is proved within
/// `reach` of `at` ([`Curve::stays_within`]), a curve that leaves and comes back too: at least
/// 63/64 of the longest whose end is, for a curve that only leaves; 0 where none is proved. Each
/// proof is paid by `pay` before it is tried.
///
/// # Errors
///
/// `pay`'s, at once.
pub(crate) fn proved_by<E>(
    curve: &Curve,
    interval: Extent1d,
    last: bool,
    (at, reach): (Point3, f64),
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<f64, E> {
    let place = |s: f64| interval.evaluate(if last { 1.0 - s } else { s });
    let units = read_units(curve);
    let mut within = |s: f64| {
        pay(units)?;
        Ok(curve.point(place(s)).distance(at) <= reach
            && curve.stays_within(place(0.0), place(s), at, reach))
    };
    let mut hi = 1.0;
    if within(hi)? {
        return Ok(1.0);
    }
    while !within(0.5 * hi)? {
        hi *= 0.5;
        if hi <= f64::EPSILON {
            return Ok(0.0);
        }
    }
    let mut lo = 0.5 * hi;
    for _ in 0..6 {
        let mid = 0.5 * (lo + hi);
        if within(mid)? {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(lo)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A closed cubic loop whose closing legs are `leg` and 1.37 `leg` long, the last
    /// turned off the first's line by `kink` (radians, about), turned by a fixed rotation
    /// and moved by `shift`.
    fn closed_loop(leg: f64, kink: f64, shift: f64) -> Curve {
        let raw = [
            [0.0, 0.0, 0.0],
            [leg, 0.0, 0.0],
            [2.0, 2.0, 0.3],
            [0.0, 3.0, 0.7],
            [-2.0, 2.0, 0.2],
            [-1.37 * leg, -1.37 * leg * kink, 0.0],
            [0.0, 0.0, 0.0],
        ];
        // a rotation by 0.7 about (1, 2, 3) / |(1, 2, 3)|, then the shift: the rounding a
        // moved copy's points carry
        let k = Vec3::new(1.0, 2.0, 3.0);
        let k = k / k.length();
        let (s, c) = fmath::sin_cos(0.7);
        let turn = |p: [f64; 3]| {
            let v = Vec3::new(p[0], p[1], p[2]);
            let r = v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
            [r.x + shift, r.y - shift, r.z + shift]
        };
        let points: Vec<[f64; 3]> = raw.iter().map(|&p| turn(p)).collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// The loop's closing tangents: the end's and the start's, along the loop.
    fn closing(curve: &Curve) -> (Tangent, Tangent) {
        (
            tangent_at(curve, 4.0, Approach::Below, true),
            tangent_at(curve, 0.0, Approach::Above, true),
        )
    }

    #[test]
    fn a_smooth_loop_closes_smoothly_in_place_and_a_million_out() {
        for shift in [0.0, 1.0e6] {
            let (a, b) = closing(&closed_loop(1.0e-4, 0.0, shift));
            assert!(a.parallel(b) && a.unit.dot(b.unit) > 0.0, "shift {shift}");
        }
        // far out the stored points' rounding alone turns the tangents past ROUNDING:
        // what a test on the bare sine refused
        let (a, b) = closing(&closed_loop(1.0e-4, 0.0, 1.0e6));
        assert!(a.unit.cross(b.unit).length() > ROUNDING);
        // in place, even on legs this short, the rounding stays below ROUNDING
        let (a, b) = closing(&closed_loop(1.0e-4, 0.0, 0.0));
        assert!(a.rounding + b.rounding < ROUNDING);
    }

    #[test]
    fn a_kinked_loop_turns_in_place_and_a_million_out() {
        for shift in [0.0, 1.0e6] {
            let (a, b) = closing(&closed_loop(1.0e-4, 1.0e-2, shift));
            assert!(!a.parallel(b), "shift {shift}");
        }
    }

    /// Two tangents in the xy plane, `deg` degrees apart.
    fn apart(deg: f64) -> (Tangent, Tangent) {
        let t = deg.to_radians();
        let at = |unit| Tangent {
            unit,
            rounding: 0.0,
        };
        (
            at(Vec3::new(1.0, 0.0, 0.0)),
            at(Vec3::new(fmath::cos(t), fmath::sin(t), 0.0)),
        )
    }

    /// The pin's `sm_TestG1Continuity` at its default tolerance: a blended joint runs on under
    /// 10 degrees, whatever the size, and not over it, nor where the next edge turns back; at 10
    /// degrees it runs on ([`within_tangency`]).
    /// With no blend only a parallel joint runs on.
    #[test]
    fn a_blended_joint_runs_on_under_the_pin_s_ten_degrees() {
        let blended = Turns::of(Some(Length::from_mm(2.0)));
        for deg in [0.0, 1e-9, 4.4e-2, 1.0, 9.999, 10.0, 10.0 + 1e-9] {
            let (a, b) = apart(deg);
            assert!(blended.joint(a, b).is_some(), "{deg}");
        }
        for deg in [10.000_001, 10.0001, 10.01, 45.0, 170.0, 180.0] {
            let (a, b) = apart(deg);
            assert!(blended.joint(a, b).is_none(), "{deg}");
        }
        let bare = Turns::of(None);
        let (a, b) = apart(0.0);
        assert_eq!(bare.joint(a, b), Some(false));
        assert_eq!(blended.joint(a, b), Some(false));
        let (a, b) = apart(1.0);
        assert_eq!(blended.joint(a, b), Some(true));
        for deg in [1e-6, 4.4e-2, 9.0] {
            let (a, b) = apart(deg);
            assert!(bare.joint(a, b).is_none(), "{deg}");
        }
    }

    /// Two spline edges (Bezier cubics) that meet at (10, 0, 0), the first arriving along +x and
    /// the second leaving `deg` degrees up from it, read the way a chain reads recorded edges
    /// ([`tangent_at`] at the end and the start): the control polygons' own angle is the truth,
    /// so a pair 9.99 degrees apart runs on whatever the legs' lengths and one 10.01 degrees
    /// apart does not, blended; unblended neither does.
    #[test]
    fn spline_edges_turned_either_side_of_the_pin_s_ten_degrees() {
        let cubic = |points: [[f64; 3]; 4]| {
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
            ))
        };
        let blended = Turns::of(Some(Length::from_mm(2.0)));
        let bare = Turns::of(None);
        for (deg, runs_on) in [
            (0.5, true),
            (9.99, true),
            (9.999_999, true),
            (10.000_001, false),
            (10.01, false),
            (30.0, false),
        ] {
            let t = f64::to_radians(deg);
            for (before, after) in [(1.0, 1.0), (0.2, 7.0)] {
                let a = cubic([
                    [0.0, 0.0, 0.0],
                    [3.0, 0.0, 0.0],
                    [10.0 - before, 0.0, 0.0],
                    [10.0, 0.0, 0.0],
                ]);
                let b = cubic([
                    [10.0, 0.0, 0.0],
                    [10.0 + after * fmath::cos(t), after * fmath::sin(t), 0.0],
                    [14.0, 3.0, 1.0],
                    [18.0, 3.0, 2.0],
                ]);
                let (end, start) = (
                    tangent_at(&a, 1.0, Approach::Below, true),
                    tangent_at(&b, 0.0, Approach::Above, true),
                );
                assert_eq!(
                    blended.joint(end, start).is_some(),
                    runs_on,
                    "{deg} degrees, legs {before} and {after}"
                );
                assert!(bare.joint(end, start).is_none(), "{deg} degrees");
            }
        }
    }

    #[test]
    fn an_analytic_curves_direction_carries_no_rounding_of_its_place() {
        let c = Curve::Line(
            scx_curve::Line::new(Point3::new(1.0e6, -1.0e6, 1.0e6), Vec3::new(1.0, 2.0, 3.0))
                .unwrap(),
        );
        assert_eq!(tangent_at(&c, 0.0, Approach::Above, true).rounding, 0.0);
    }

    /// How far the fitted edge's end stands from its faces' direction there, as a pin's
    /// rolled end arc does.
    const FIT: f64 = 2.0e-4;

    /// The pieces the fitted arc is stored in, and its leg at each end: an arc of 0.5 of
    /// radius 20.
    const SPANS: u32 = 64;
    const LEG: f64 = 20.0 * 0.5 / (3.0 * SPANS as f64);

    /// A bar whose front wall runs along `+x` to `(0, 0)` and goes on as a cylinder of 20
    /// turned `corner` off it there; the cylinder's top edge is stored as a spline leaving
    /// the joint [`FIT`] off the edge's true direction, half of it out of the top. Answers
    /// the top's line, the spline and their vertex.
    fn fitted_bar(corner: f64) -> (Brep, EdgeId, EdgeId, VertexId) {
        use scx_brep::Document;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let (doc, r, sweep, h) = (Document::default(), 20.0, 0.5, 10.0);
        let (s, c) = fmath::sin_cos(corner);
        let (s1, c1) = fmath::sin_cos(corner + sweep);
        let o = Point2::new(-r * s, r * c);
        let end = Point2::new(o.x + r * s1, o.y - r * c1);
        let q = Point2::new;
        let segs = vec![
            Segment::line(q(-20.0, 0.0), q(0.0, 0.0)),
            Segment::arc(o, q(0.0, 0.0), end, Sense::Forward),
            Segment::line(end, q(end.x, 15.0)),
            Segment::line(q(end.x, 15.0), q(-20.0, 15.0)),
            Segment::line(q(-20.0, 15.0), q(-20.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let near = |p: Point3| {
            body.edges()
                .find(|e| {
                    matches!(e.shape(), EdgeShape::Curve { curve, interval }
                        if (curve.point(interval.mid()) - p).length() < 1.0e-6)
                })
                .unwrap()
        };
        let (sm, cm) = fmath::sin_cos(corner + sweep / 2.0);
        let line = near(Point3::new(-10.0, 0.0, h)).id();
        let arc = near(Point3::new(o.x + r * sm, o.y - r * cm, h));
        let at = Point3::new(0.0, 0.0, h);
        let joint = [arc.start(), arc.end()]
            .into_iter()
            .find(|v| (v.point() - at).length() < 1.0e-9)
            .unwrap()
            .id();
        // the arc's C1 cubic in SPANS pieces, its leg at the joint turned
        let (exact, [a, b]) = curve_of(&body, arc.id()).unwrap();
        let step = (b - a) / f64::from(SPANS);
        let (mut points, mut knots) = (Vec::new(), vec![a; 4]);
        for k in 0..=SPANS {
            let t = if k == SPANS {
                b
            } else {
                a + step * f64::from(k)
            };
            let jet = exact.jet::<1>(t, Approach::Above);
            let leg = jet.d[0] * (step / 3.0);
            if k == 0 {
                points.push(jet.point);
            } else {
                points.push(jet.point - leg);
            }
            if k == SPANS {
                points.push(jet.point);
            } else {
                points.push(jet.point + leg);
            }
            if 0 < k && k < SPANS {
                knots.extend([t; 2]);
            }
        }
        knots.extend([b; 4]);
        let turned = if arc.start().id() == joint {
            1
        } else {
            points.len() - 2
        };
        let off = FIT * LEG * core::f64::consts::FRAC_1_SQRT_2;
        points[turned] += Vec3::new(s, -c, 1.0) * off;
        let points = points.into_iter().map(Point3::to_array).collect();
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let arc = arc.id();
        let mut draft = body.clone().into_draft();
        let g = draft.edge_mut(arc).unwrap();
        g.shape = EdgeShape::Curve {
            curve,
            interval: Extent1d::new(a, b).unwrap(),
        };
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, line, arc, joint)
    }

    /// A bar 10 high whose side `y = 0` meets a boss 20 high of radius 5 about the origin's
    /// `(0, 3)` at `(4, 0)`, the boss's seam there: the end of the bar's top edge along that side,
    /// `(v, the edge, the arc the bar's top meets the boss on)`.
    fn bar_into_a_boss_at_its_seam() -> (Brep, VertexId, EdgeId, EdgeId) {
        use scx_brep::Document;
        use scx_num::frame::Frame;
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let (z, mm) = (Vec3::new(0.0, 0.0, 1.0), Length::from_mm);
        let f = Frame::new(Point3::new(0.0, 3.0, 0.0), z, Vec3::new(0.8, -0.6, 0.0)).unwrap();
        let boss = scx_make::cylinder(&f, mm(5.0), mm(20.0), &mut plain.cx(&doc)).unwrap();
        let size = [mm(20.0), mm(6.0), mm(10.0)];
        let bar = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let union = scx_boolean::BooleanOp::Union;
        let body = scx_boolean::boolean(&boss.body, &bar.body, union, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let at = Point3::new(4.0, 0.0, 10.0);
        let v = body
            .vertices()
            .find(|v| (v.point() - at).length() < 1e-9)
            .unwrap()
            .id();
        let near = |p: Point3| {
            body.edges()
                .filter(|e| e.ends().contains(&v))
                .find(|e| {
                    matches!(e.shape(), EdgeShape::Curve { curve, interval }
                        if (curve.point(interval.mid()) - p).length() < 1e-6)
                })
                .unwrap()
                .id()
        };
        let rim = near(Point3::new(12.0, 0.0, 10.0));
        let arc = near(Point3::new(5.0, 3.0, 10.0));
        (body, v, rim, arc)
    }

    /// `body` with the end of `arc`'s curve at `v` a repeated control point: its first
    /// derivative there is 0, so no tangent is read. The curve is the arc's cubic Hermite in
    /// [`STEPS`] even spans, with a span [`STALL`] of the interval long beside `v` whose leg at
    /// `v` has no length: it leaves the arc by no more than that span's length, well within the
    /// resolution.
    fn stalled_at(body: &Brep, arc: EdgeId, v: VertexId) -> Brep {
        use scx_num::extent1d::Extent1d;
        const STEPS: u32 = 64;
        const STALL: f64 = 1e-7;
        let at_start = body.edge(arc).unwrap().start().id() == v;
        let (exact, [a, b]) = curve_of(body, arc).unwrap();
        let mut ts: Vec<f64> = (0..STEPS)
            .map(|k| a + (b - a) * f64::from(k) / f64::from(STEPS))
            .collect();
        ts.push(b);
        if at_start {
            ts.insert(1, a + (b - a) * STALL);
        } else {
            ts.insert(ts.len() - 1, b - (b - a) * STALL);
        }
        let (mut points, mut knots) = (vec![exact.point(a)], vec![a; 4]);
        for w in ts.windows(2) {
            let (s, t) = (
                exact.jet::<1>(w[0], Approach::Above),
                exact.jet::<1>(w[1], Approach::Below),
            );
            let leg = (w[1] - w[0]) / 3.0;
            points.push(s.point + s.d[0] * leg);
            points.push(t.point - t.d[0] * leg);
            points.push(t.point);
            knots.extend([w[1]; 3]);
        }
        knots.push(b);
        let n = points.len();
        if at_start {
            points[1] = points[0];
        } else {
            points[n - 2] = points[n - 1];
        }
        let k = KnotVector::new(3, knots).unwrap();
        let points = points.into_iter().map(Point3::to_array).collect();
        let mut draft = body.clone().into_draft();
        draft.edge_mut(arc).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap())),
            interval: Extent1d::new(a, b).unwrap(),
        };
        draft
            .finish(&scx_brep::Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// Row PF6562 (review 1222dO): a round ending on a boss across the boss's own seam is cut
    /// by the wall's two sectors where the edges there are read to leave across it. Where a
    /// side edge's tangent cannot be read (its first control point repeated), nothing says it
    /// does not leave along the round's edge, so the end is not said to be cut.
    #[test]
    fn an_end_whose_side_edge_has_no_tangent_is_not_said_to_be_cut_by_two() {
        let (body, v, rim, arc) = bar_into_a_boss_at_its_seam();
        let cut = |b: &Brep| {
            let supports: Vec<FaceId> = b.edge(rim).unwrap().fins().map(|f| f.face).collect();
            let others: Vec<EdgeId> = b
                .vertex(v)
                .unwrap()
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| e != rim)
                .collect();
            crate::corner::cut_by_two(b, &others, supports.try_into().unwrap(), rim, v)
        };
        let (_, [f, g]) = cut(&body).unwrap();
        assert_eq!(f, g, "the one wall, across its seam");
        assert_eq!(cut(&stalled_at(&body, arc, v)), None);
    }

    /// A joint whose faces run on smoothly is smooth though its fitted edge leaves it
    /// [`FIT`] off; a joint whose faces meet in a corner stays one, from just over
    /// [`ROUNDING`] up, with the same fit. Both ways along the chain, in place and turned.
    #[test]
    fn a_fitted_edge_runs_on_where_its_faces_do_and_never_over_a_corner() {
        let turned = scx_testkit::relations::turned();
        for (corner, smooth) in [
            (0.0, true),
            (2.0e-9, false),
            (-2.0e-9, false),
            (1.0e-7, false),
            (1.0e-4, false),
            (-1.0e-4, false),
            (1.0e-3, false),
        ] {
            let (body, line, arc, v) = fitted_bar(corner);
            let moved = scx_testkit::relations::moved(&body, &turned).unwrap();
            for (b, place) in [(&body, "in place"), (&moved, "turned")] {
                for [x, y] in [[line, arc], [arc, line]] {
                    assert_eq!(
                        runs_on(b, x, y, v),
                        Ok(smooth),
                        "a corner of {corner:e}, {place}"
                    );
                }
            }
        }
    }

    /// Row `PF7118`: a link over a pair is read at its outer ends, on the edge that ends there,
    /// whichever way the chain runs; its faces are those of both edges.
    #[test]
    fn a_link_over_a_pair_is_read_at_its_outer_ends() {
        let body = crate::link_edge::tests::rods(90.0);
        let pair = crate::link_edge::tests::a_pair(&body);
        let ([first, last], [start, end]) = (pair.edges(), pair.ends(&body).unwrap());
        for (forward, [into, out], [from, to]) in [
            (true, [first, last], [start, end]),
            (false, [last, first], [end, start]),
        ] {
            let link = Link {
                pieces: EdgePieces::pair([into, out]),
                forward,
            };
            for (exit, edge, vertex) in [(false, into, from), (true, out, to)] {
                assert_eq!(link.end_vertex(&body, exit), Ok(vertex));
                let alone = Link::over(edge, forward);
                let got = chain_tangent(&body, &link, exit).unwrap();
                let own = chain_tangent(&body, &alone, exit).unwrap();
                assert_eq!((got.unit, got.rounding), (own.unit, own.rounding));
            }
        }
        let chain = Chain::over_pair([first, last]);
        for f in body.faces() {
            let beside = pair.faces(&body).contains(&f.id());
            let along = crate::insert::along_every_link(&body, &chain, f.id());
            assert_eq!(along, beside);
        }
    }

    /// A net ends at its own seam unless it has a period across it: one along the seam says
    /// nothing (a torus's net, its two seams the cuts of `u` and of `v`, each period taken off in
    /// turn).
    #[test]
    fn a_net_ends_at_its_seam_without_a_period_across_it() {
        use scx_brep::op::PlainCx;
        let doc = scx_brep::Document::default();
        let [major, minor] = [3.0, 1.0].map(Length::from_mm);
        let world = Frame::WORLD;
        let ring = scx_make::torus(&world, major, minor, &mut PlainCx::new().cx(&doc));
        let nets = scx_bodyq::nurbs_twin(&ring.unwrap().body, &[])
            .unwrap()
            .body;
        let mut read = 0;
        for open in [[false, false], [true, false], [false, true], [true, true]] {
            let mut draft = nets.clone().into_draft();
            let id = nets.faces().next().unwrap().id();
            let Surface::Nurbs(net) = nets.face(id).unwrap().surface() else {
                panic!("a net");
            };
            let net = (**net).clone().with_periods().opened(open);
            draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net.clone()));
            let body = (draft.finish(&doc).map_err(|u| u.cause)).unwrap().0;
            let face = body.face(id).unwrap();
            for x in body.edges() {
                let [u, v] = crate::trace::apart_along(face, &net, x.id()).unwrap();
                assert!(u != v, "a seam cuts one axis");
                assert_eq!(ends_at(face, x.id()), if u { open[0] } else { open[1] });
                read += 1;
            }
        }
        assert_eq!(read, 8);
    }

    /// A blended chain takes a fitted edge's joint as the pin does, a turn within its
    /// tangency tolerance that both runs reach in one section (row `PF1001`, the pin's Join);
    /// unblended, the edge's faces still say it runs on straight (row `PF840`).
    #[test]
    fn a_blended_chain_turns_at_a_fitted_joint_and_an_unblended_one_runs_on() {
        let (body, line, arc, v) = fitted_bar(0.0);
        let plain = Chain::new(&body, &[line, arc]).unwrap();
        assert_eq!(plain.links().len(), 2);
        assert!(!plain.turns_at(v));
        let rolled = Chain::rolled(&body, &[line, arc], Some(Length::from_mm(2.0)), false).unwrap();
        assert!(rolled.turns_at(v));
    }

    /// A net face is read as the face it is: with the top stored as a net that is the plane
    /// itself the joint runs on as before, and with the net turned by 2e-9 rad about the
    /// joint's normal to the line it is a corner.
    #[test]
    fn a_net_s_normal_reads_the_joint_as_the_net_has_it() {
        let (body, line, arc, v) = fitted_bar(0.0);
        assert_eq!(runs_on(&body, line, arc, v), Ok(true));
        // the arc's faces are the cylinder and the top
        let (top, plane) = body
            .edge(arc)
            .unwrap()
            .fins()
            .map(|f| (f.face, body.face(f.face).unwrap().surface().clone()))
            .find(|(_, s)| matches!(s, Surface::Plane(_)))
            .unwrap();
        let up = plane.normal(Point2::new(0.0, 0.0), ABOVE).unwrap().as_vec();
        let with_top = |tilt: f64| {
            // the plane turned by `tilt` about the line through the joint along y
            let at = |u: f64, v: f64| {
                let p = plane.point(Point2::new(u, v));
                (p + up * (tilt * p.x)).to_array()
            };
            let knots = || KnotVector::new(1, vec![-50.0, -50.0, 50.0, 50.0]).unwrap();
            let points = vec![
                at(-50.0, -50.0),
                at(-50.0, 50.0),
                at(50.0, -50.0),
                at(50.0, 50.0),
            ];
            let net = Net::new(2, 2, points).unwrap();
            let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            let mut draft = body.clone().into_draft();
            draft.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
            draft
                .finish(&scx_brep::Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0
        };
        assert_eq!(runs_on(&with_top(0.0), line, arc, v), Ok(true));
        // the far end, 20 from the joint, moves 20 times the tilt: within the edges' fit
        for tilt in [2.0e-9, -2.0e-9, 1.0e-7] {
            assert_eq!(runs_on(&with_top(tilt), line, arc, v), Ok(false), "{tilt}");
        }
    }

    /// Row `PF2218`: a side edge split by a bare vertex (two pieces between the same two
    /// faces, nothing else there, as a seam turned off them leaves) is continued across it by
    /// the side edge's walk ([`side_chain`]), with no seam; the chain's run-on across seams'
    /// vertices ([`across_seam_vertex`]) does not take it, as the pin's does not. A block's
    /// corner (three edges, none a seam) is no step.
    #[test]
    fn a_side_edge_runs_on_across_a_bare_vertex() {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;

        let doc = Document::default();
        let made = scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let body = made.body;
        // a vertical edge: its ends 10 apart in z
        let up = body
            .edges()
            .find(|e| {
                let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                (a.z - b.z).abs() > 9.0
            })
            .unwrap();
        let (e, [lo, hi]) = (up.id(), up.ends());
        assert!(side_chain(&body, e, lo).unwrap().is_empty());
        let EdgeShape::Curve { interval, .. } = up.shape() else {
            panic!("no curve");
        };
        let mut draft = body.edit();
        let (w, piece) = draft.split_edge(e, interval.mid()).unwrap();
        let split = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        // the split edge's id keeps one piece; the walk from its far end crosses `w`
        let (first, other) = if split.edge(e).unwrap().ends().contains(&lo) {
            (e, piece)
        } else {
            (piece, e)
        };
        let steps = side_chain(&split, first, lo).unwrap();
        assert_eq!(
            steps,
            vec![SeamStep {
                at: w,
                seam: None,
                next: other,
            }]
        );
        assert_eq!(across_seam_vertex(&split, first, w), Ok(None));
        assert!(split.edge(other).unwrap().ends().contains(&hi));
    }

    /// An outline from (0, 0) along +x: `(length, radius, kink)` pieces, each turned off
    /// the one before by `kink` (radians), a finite radius a convex arc (material on the
    /// right), closed by a wall 30 long square to the last piece and back by (0, -30).
    /// Returns the outline and where each piece ends.
    fn outline(pieces: &[(f64, f64, f64)]) -> (Vec<scx_planar::Segment>, Vec<Point2>) {
        use scx_planar::Segment;
        let mut cur = Point2::new(0.0, 0.0);
        let mut head = 0.0_f64;
        let (mut out, mut ends) = (vec![], vec![]);
        for &(len, big, kink) in pieces {
            head += kink;
            let next = if big.is_finite() {
                let phi = len / big;
                let c = Point2::new(
                    cur.x + big * fmath::sin(head),
                    cur.y - big * fmath::cos(head),
                );
                let a1 = fmath::atan2(cur.y - c.y, cur.x - c.x) - phi;
                let e = Point2::new(c.x + big * fmath::cos(a1), c.y + big * fmath::sin(a1));
                out.push(Segment::arc(c, cur, e, Sense::Reversed));
                head -= phi;
                e
            } else {
                let e = Point2::new(
                    cur.x + len * fmath::cos(head),
                    cur.y + len * fmath::sin(head),
                );
                out.push(Segment::line(cur, e));
                e
            };
            ends.push(next);
            cur = next;
        }
        let f = Point2::new(
            cur.x + 30.0 * fmath::sin(head),
            cur.y - 30.0 * fmath::cos(head),
        );
        out.push(Segment::line(cur, f));
        out.push(Segment::line(f, Point2::new(0.0, -30.0)));
        out.push(Segment::line(
            Point2::new(0.0, -30.0),
            Point2::new(0.0, 0.0),
        ));
        (out, ends)
    }

    /// Row PF2877: a plate whose front wall (a long convex arc, then a line) and top (a
    /// plane, then a long convex arc) each fold by `kink` where the round along its front top
    /// edges turns, so that the two creases, a vertical one in the wall and one across the
    /// top, meet at that vertex (four edges there), the vertex, and the two creases.
    fn two_creases_at_one_vertex(kink: f64) -> (Brep, Point3, EdgeId, EdgeId) {
        use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
        let (h, big, l) = (3.0, 1.0e5, 5.0);
        let doc = scx_brep::Document::default();
        let span = |lo: f64, hi: f64| scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi));
        let (wall, ends) = outline(&[(50.0, big, 0.0), (l, f64::INFINITY, kink)]);
        let v = ends[0];
        let region = scx_planar::Region::new(wall, vec![], doc.resolution()).unwrap();
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plate = scx_make::extrude(
            &region,
            &up,
            span(0.0, h + 2.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the top's outline in x and z, from one before the plate's start to past its end
        let (top, _) = outline(&[(v.x + 1.0, f64::INFINITY, 0.0), (l + 20.0, big, kink)]);
        let region = scx_planar::Region::new(top, vec![], doc.resolution()).unwrap();
        let across = Frame::new(
            Point3::new(-1.0, 1.0, h),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let roof = scx_make::extrude(
            &region,
            &across,
            span(0.0, 41.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_boolean::boolean(&plate, &roof, scx_boolean::BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body;
        let corner = Point3::new(v.x, v.y, h);
        // the edge whose middle is nearest `q`
        let near = |q: Point3| {
            let mid = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(0.5 * (interval.min() + interval.max())) - q).length()
                }
                EdgeShape::Collapsed => f64::INFINITY,
            };
            body.edges()
                .min_by(|a, b| mid(a).total_cmp(&mid(b)))
                .unwrap()
                .id()
        };
        let (wall, top) = (
            near(Point3::new(v.x, v.y, 0.5 * h)),
            near(Point3::new(v.x, -15.0, h)),
        );
        (body, corner, wall, top)
    }

    #[test]
    fn two_creases_meeting_at_one_vertex_share_the_bound() {
        let reach = 1.0 + std::f64::consts::SQRT_2;
        let bound = crate::join_gap::behind(reach, 1.0e-5, TANGENCY_TOL);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (k, shared) in [(0.2, true), (0.6, false)] {
            let (body, corner, wall, top) = two_creases_at_one_vertex(k * bound);
            for (one, other) in [(wall, top), (top, wall)] {
                let at = along(&body, one).unwrap();
                // each alone is unseen
                assert!(unseen_at(&body, one, &at, reach, 1.0, &mut budget, &stop).unwrap());
                let ways = share(&body, one, corner, reach, &mut budget, &stop).unwrap();
                // under the split, both counted (the walk skipped the other, at its own
                // vertex, and gave each the whole bound); past it, read as before
                if shared {
                    assert!(
                        ways.is_some_and(|w| w >= 4.0),
                        "k {k} {one:?} {other:?}: {ways:?}"
                    );
                } else {
                    assert_eq!(ways, None, "k {k} {one:?} {other:?}");
                }
            }
        }
    }

    /// Row `PF5771` (t2 1218zzGM): a knife edge (the plate whose arc runs tangent into its
    /// end line, the two walls folded back onto each other along the edge, a cusp whose
    /// curvature gap is resolved) is no smooth seam at any parameter: [`smooth_at`] reads it
    /// as [`smooth_seam`] does, not as a smooth continuation.
    #[test]
    fn a_knife_edge_is_no_smooth_seam_where_a_rail_crosses_it() {
        use scx_brep::{Document, EdgeShape};
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let (l, r, h) = (42.0, 21.0, 10.0);
        let q = Point2::new;
        let doc = Document::default();
        let segs = vec![
            Segment::line(q(0.0, 0.0), q(0.0, -r)),
            Segment::line(q(0.0, -r), q(l - r, -r)),
            Segment::arc(q(l, -r), q(l - r, -r), q(l, 0.0), Sense::Reversed),
            Segment::line(q(l, 0.0), q(0.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let body = made::extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(h)),
            &doc,
        )
        .unwrap()
        .body;
        let at = Point3::new(l, 0.0, 5.0);
        let (mut near, mut edge) = (f64::INFINITY, None);
        for e in body.edges() {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                let d = (curve.point(interval.mid()) - at).length();
                if d < near {
                    (near, edge) = (d, Some((e.id(), interval.mid())));
                }
            }
        }
        assert!(near < 1e-6);
        let (edge, t) = edge.unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let r = read(&body, edge, t, &mut budget, &stop).unwrap();
        // the cusp's second order is resolved: the knife-edge rule's sides, with a gap
        let (_, gap) = decide_sides(&body, edge, &r, 1.0).unwrap();
        assert!(gap.is_some_and(|g| g > 0.04), "{gap:?}");
        assert!(!smooth_at(&body, edge, t, &mut budget, &stop).unwrap());
        assert!(!smooth_seam(&body, edge, &mut budget, &stop).unwrap());
    }

    /// A crease folded past the bound a round's reach allows is not read unseen.
    #[test]
    fn a_crease_folded_past_the_bound_is_not_read_unseen() {
        let reach = 1.0 + std::f64::consts::SQRT_2;
        let bound = crate::join_gap::behind(reach, 1.0e-5, TANGENCY_TOL);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (body, _, wall, _) = two_creases_at_one_vertex(1.2 * bound);
        let at = along(&body, wall).unwrap();
        assert!(!unseen_at(&body, wall, &at, reach, 1.0, &mut budget, &stop).unwrap());
    }

    /// Row PF6126: a round holds a spline wall run on past its edge, and its contact with the
    /// wall is no crease: the run-on is the wall carried on. A wall one point of whose net is a
    /// unit in the last place off is another wall, whose crease is read; so is one run on by its
    /// end pieces' own polynomials in place of the ruled extension.
    #[test]
    fn a_spline_wall_run_on_is_the_wall_and_no_other_is() {
        let wall = |last: f64| {
            let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 20.0],
                [5.0, 2.0, 0.0],
                [5.0, 1.0, 20.0],
                [10.0, 0.0, 0.0],
                [9.0, last, 20.0],
            ];
            NurbsSurface::new(u, v, Net::new(3, 2, net).unwrap(), None).unwrap()
        };
        let own = wall(0.5);
        let to = Extent2d::from_corners(Point2::new(-1.0, 0.0), Point2::new(2.0, 1.0)).unwrap();
        let on = Surface::Nurbs(Arc::new(crate::trace::ruled_over(&own, to).unwrap()));
        let at = Point2::new(0.3, 0.0);
        assert!(carried(&Surface::Nurbs(Arc::new(own.clone())), &on, at));
        // the same foot row, so the same point at `at`: the net alone tells them apart
        let other = Surface::Nurbs(Arc::new(wall(0.5_f64.next_up())));
        assert_eq!(other.point(at), on.point(at));
        assert!(!carried(&other, &on, at));
        let smooth = Surface::Nurbs(Arc::new(own.extended(to).unwrap()));
        assert!(!carried(&Surface::Nurbs(Arc::new(own)), &smooth, at));
    }
}
