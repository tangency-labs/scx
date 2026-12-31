// Written for solidcorex. Apache-2.0.
//! The crease trim of a ring of rounds on one net (row `PF7501`): every edge of a closed ring
//! about one face written as a net is rounded, each two meet at a turn, and a rail leaves that
//! face across its rim (a dimple's edges with a notch, rounded wide enough to run over the
//! dimple's rim).
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`): the rounds' corners are
//! made first, in the session, on the supports continued past their faces; the sheet they make
//! together, corners included, is then sectioned by the body's faces, and the pieces in the
//! material are sewn in.
//!
//! **Here** the same, on what is ported of each step:
//!
//! - the rounds are traced with the shared net continued past its rim
//!   ([`crate::plan::plan_continuing`]) and their corners solved as the insert solves them
//!   ([`crate::corner::mitre`]);
//! - [`lamina`] writes them as one sheet: a face per round, two neighbours sharing their mitre.
//!   A ring has no open end, so no end face is read;
//! - where the two rounds at a turn reach the sharp edge between their walls apart
//!   ([`FaceEnd::SideCut`]), the wider ends past its mitre on its cut by the other's wall run on
//!   past that edge. The part of the wall between the cut, the other round's rail run on and the
//!   edge is a face of the sheet too, a *step* (the pin's `bevel_gap_patch`), on the wall's own
//!   surface continued. The wall takes that surface before the trim, so a step is merged into it
//!   after, equal to the bit;
//! - the sheet is then trimmed and sewn in as any other ([`super::trimmed_in`]).
//!
//! **Gaps.** Every use of a mitre, a cut and a step's sides records its own distance from the
//! edge, proved within the tolerance ([`crate::geom::on_surfaces`]); an edge keeps the record
//! its solve made (a marched mitre's owes [`Owed::RibTangentEnd`](scx_num::cert::Owed)). A
//! corner the march closes after the intersector declined owes `Owed::ScxRetry`, as it does in
//! the insert.
//!
//! **Taken** ([`net_ring`]) from the ring's edges and the shared face's kind as written, before
//! anything is built. A ring about any other surface keeps the closed forms ([`crate::crease`]).

use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;

use super::{
    Arc, BlendAsk, Brep, Budget, CreaseSheet, Curve, Curve2, Cx, EdgeId, EdgeShape, Extent1d,
    FaceId, GeomError, InsertError, Point3, RegionEdge, RegionFace, RegionUse, Sense, SheetFace,
    Step, Surface, VertexId, loop_order, open_sheet, trimmed_in,
};
use crate::crease_trim::Creased;
use crate::geom::{BlendFace, FaceEnd, FaceRail, Rib, SideGap};
use crate::{Bend, CornerKind, Overflow, Plan, PlanError};

/// The net the edges of `plan` ring, where the plan is a ring of rounds on it this module
/// takes: every chain one convex edge, every one a round of one radius, the same along each edge
/// and on all of them (a ring of rounds of two radii is not taken), every one bordering one face
/// written as a net, each end a turn of two of them, all one closed ring, of any length; some
/// edge no line (a ring of lines is the closed forms', on nets proved planes); and every overflow
/// a rail leaving that face. Read from the topology and the kinds as written: no net is asked
/// what it looks like.
pub(crate) fn net_ring(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Option<FaceId> {
    let mut edges = Vec::with_capacity(plan.chains().len());
    let mut size = None;
    for p in plan.chains() {
        let [link] = p.chain().links() else {
            return None;
        };
        let ask = asks.get(p.ask())?;
        let one_radius = matches!(ask.section, scx_surface::blend::Section::Circle)
            && matches!(ask.size, crate::Size::Radius(_));
        let one_radius = one_radius && *size.get_or_insert(&ask.size) == &ask.size;
        if p.bend() != Bend::Convex || p.chain().is_closed() || !one_radius {
            return None;
        }
        edges.push(body.edge(link.pieces().single()?)?);
    }
    let first = edges.first()?;
    let shared = first
        .fins()
        .map(|f| f.face)
        .find(|&f| edges.iter().all(|e| e.fins().any(|x| x.face == f)))?;
    if !matches!(body.face(shared)?.surface(), Surface::Nurbs(_)) {
        return None;
    }
    // round the ring from the first edge's end back to its start, over every edge once
    let [start, mut at] = first.ends();
    let mut left: Vec<_> = edges.iter().skip(1).collect();
    while at != start {
        let i = left.iter().position(|e| e.ends().contains(&at))?;
        let [a, b] = left.swap_remove(i).ends();
        at = if a == at { b } else { a };
    }
    if !left.is_empty() || edges.len() < 2 {
        return None;
    }
    let turns = edges.iter().flat_map(|e| e.ends()).all(|v| {
        plan.corner(v)
            .is_some_and(|c| c.kind() == CornerKind::Turn && c.blended().len() == 2)
    });
    let tol = body.resolution().approx().mm();
    let bent = edges.iter().any(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            crate::flat::line_of(curve, *interval, tol).is_none()
        }
        EdgeShape::Collapsed => false,
    });
    let off_shared = !plan.overflows().is_empty()
        && plan.overflows().iter().all(|o| match o {
            Overflow::Leaves { chain, run, leave } => plan
                .chains()
                .get(*chain)
                .and_then(|p| p.trace())
                .and_then(|t| t.runs().get(*run))
                .and_then(|r| r.faces().get(leave.rail()).copied())
                .is_some_and(|f| f == shared),
            _ => false,
        });
    (turns && bent && off_shared).then_some(shared)
}

/// The body less the rounds of `asks`, a ring on the net `shared` ([`net_ring`]; module docs).
/// `None` where a trace, a corner or a step of the trim is refused: the caller's refusal then
/// stands. Nothing is tried again.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn ring_trim(
    body: &Brep,
    asks: &[BlendAsk],
    shared: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some((body, sheet)) = ring_sheet(body, asks, shared, budget, cx)? else {
        return Ok(None);
    };
    trimmed_in(&body, &sheet, (crate::balance::Share::Apart, budget), cx)
}

/// A builder's refusal, which leaves the sheet unmade; a spent budget and a stop stay errors.
fn refused<T>(e: GeomError) -> Result<Option<T>, InsertError> {
    match e {
        GeomError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        GeomError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    }
}

/// The ring's sheet, with the body its walls run on in.
fn ring_sheet(
    body: &Brep,
    asks: &[BlendAsk],
    shared: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, CreaseSheet)>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let proofs = cx.settings.proofs;
    // perf: the ring is planned a second time, its shared net's rails traced on past the rim
    // (PF7501)
    let plan = match crate::plan::plan_continuing(
        body,
        asks,
        [shared; 2],
        [None; 2],
        tolerance,
        budget,
        cx.stop,
        // no round of a closed ring ends at a wall
        proofs.into(),
        cx.promotes(),
    ) {
        Ok(p) => p,
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(e));
        }
        Err(_) => return Ok(None),
    };
    if !plan.overflows().is_empty() {
        return Ok(None);
    }
    let turned: Vec<EdgeId> = (plan.corners().iter())
        .flat_map(|c| c.blended().iter().copied())
        .collect();
    let fit = scx_surface::blend::NetFit::Exact;
    let mut all: Vec<Vec<BlendFace>> = Vec::with_capacity(plan.chains().len());
    let mut blends = Vec::with_capacity(plan.chains().len());
    let mut bound = 0.0_f64;
    for (chain, planned) in plan.chains().iter().enumerate() {
        // each net is the round's exact section where a rail crosses an edge of its face: the
        // round's section by the face past the rim runs along the rim there, and a net off the
        // round by its allowance moves its end far along it (as [`crate::crease_ring`]'s creases)
        // perf: one search of each rail against each edge of its face
        let mut stations = Vec::new();
        for r in planned.trace().into_iter().flat_map(crate::Trace::runs) {
            bound = bound.max(r.bound());
            match crate::crease_ring::rail_crossings(body, r, tolerance.mm(), budget, cx.stop) {
                Ok(at) => stations.extend(at),
                Err(scx_curve::CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(scx_curve::CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            }
        }
        let nets = crate::geom::NetPlan {
            stations: &stations,
            turned: &turned,
            balls: &[],
            proofs,
            small_turns: crate::SmallTurns::Bend,
        };
        let (faces, of) = match crate::geom::chain_faces(
            body, &plan, chain, tolerance, fit, nets, budget, cx.stop,
        ) {
            Ok(got) => got,
            Err(e) => return refused(e),
        };
        let ([face], [_]) = (faces.as_slice(), of.as_slice()) else {
            return Ok(None);
        };
        if let Some(owed) = face.net_retried() {
            cx.scratch.owe(owed, None);
        }
        if face.sampled().is_some_and(|b| b.deferred().is_some()) {
            cx.scratch.note_deferred();
        }
        all.push(faces);
        blends.extend(of);
    }
    let Some(res) = Resolution::new(tolerance * 2.0) else {
        return Ok(None);
    };
    let reach = crate::insert::vertex_reach(tolerance.mm(), bound);
    for c in plan.corners() {
        budget.charge(1)?;
        let v = c.vertex();
        match crate::corner::mitre(
            body, &plan, &mut all, v, reach, res, budget, cx.stop, proofs,
        ) {
            Ok(owes) => owes.into_iter().for_each(|o| cx.scratch.owe(o, None)),
            Err(crate::CornerError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(crate::CornerError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        }
    }
    let faces: Vec<BlendFace> = all.into_iter().flatten().collect();
    let Some((body, walls)) = walls_run_on(body, &faces, cx) else {
        return Ok(None);
    };
    let of = plan.chains().iter().map(crate::Planned::ask).collect();
    let sheet = lamina(&body, (&faces, &blends, of), &walls, shared, budget, cx)?;
    Ok(sheet.map(|s| (body, s)))
}

/// The cut a wider round ends on past its mitre, by its neighbour's wall `wall`, and where the
/// neighbour's rail reaches the sharp edge.
struct SideStep<'a> {
    wall: FaceId,
    cut: &'a Rib,
    at: Point3,
}

/// How a round ends at a turn: the vertex, the mitre and the step past it, if any; `None` for
/// any other end.
fn turn_end(end: &FaceEnd) -> Option<(VertexId, &Rib, Option<SideStep<'_>>)> {
    match end {
        FaceEnd::Rounded { vertex, rib, .. } => Some((*vertex, rib, None)),
        FaceEnd::SideCut {
            vertex,
            face,
            ribs,
            gap: Some(SideGap::Patch { at }),
            ..
        } => {
            let [mitre, cut] = &**ribs;
            let (wall, at) = (*face, *at);
            Some((*vertex, mitre, Some(SideStep { wall, cut, at })))
        }
        _ => None,
    }
}

/// `f`'s rail on the shared face, and its other.
fn rails(f: &BlendFace, shared: FaceId) -> Option<(&FaceRail, &FaceRail)> {
    let [a, b] = f.rails();
    match (a.face() == shared, b.face() == shared) {
        (true, false) => Some((a, b)),
        (false, true) => Some((b, a)),
        _ => None,
    }
}

/// `body` with each wall that takes a step on its own surface continued over the step (the
/// same surface on the face, so its pcurves stand), and those surfaces; `None` where one has no
/// continuation there.
fn walls_run_on(
    body: &Brep,
    faces: &[BlendFace],
    cx: &Cx<'_>,
) -> Option<(Brep, Vec<(FaceId, Surface)>)> {
    let mut grown: Vec<(FaceId, Option<Extent2d>)> = Vec::new();
    for step in (faces.iter().flat_map(BlendFace::ends)).filter_map(|e| turn_end(e)?.2) {
        let over = step.cut.grown.map(|g| g.over);
        match (grown.iter_mut().find(|g| g.0 == step.wall), over) {
            (None, over) => grown.push((step.wall, over)),
            (Some(g), Some(over)) => g.1 = crate::geom::grown_box(over, g.1).or(g.1),
            (Some(_), None) => {}
        }
    }
    let mut draft = body.edit();
    let mut walls = Vec::with_capacity(grown.len());
    for (f, over) in grown {
        let rec = draft.face_mut(f)?;
        if let Some(over) = over
            && matches!(rec.surface, Surface::Nurbs(_) | Surface::Procedural(_))
        {
            rec.surface = scx_surface::extend(&rec.surface, over).ok()?.surface;
        }
        walls.push((f, rec.surface.clone()));
    }
    let (body, _) = draft.finish(cx.doc).ok()?;
    Some((body, walls))
}

/// The sheet's vertices and edges as they are written.
#[derive(Default)]
struct Table {
    vertices: Vec<Point3>,
    edges: Vec<RegionEdge>,
}

impl Table {
    fn vertex(&mut self, p: Point3) -> usize {
        self.vertices.push(p);
        self.vertices.len() - 1
    }

    /// The edge `curve` over `over` between the vertices `ends`, given in either order: the
    /// curve's start takes the nearer.
    fn edge(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        [a, b]: [usize; 2],
        accuracy: Option<Arc<scx_num::cert::Recorded>>,
    ) -> Option<usize> {
        let (pa, pb) = (*self.vertices.get(a)?, *self.vertices.get(b)?);
        let (s, e) = (curve.point(over.min()), curve.point(over.max()));
        let along = (s - pa).length() + (e - pb).length();
        let ends = if along <= (s - pb).length() + (e - pa).length() {
            [a, b]
        } else {
            [b, a]
        };
        self.edges.push(RegionEdge {
            curve: curve.clone(),
            over,
            ends,
            accuracy,
        });
        Some(self.edges.len() - 1)
    }
}

/// What two rounds share at a turn, by its vertex: their mitre's edge, and the vertices where
/// their rails on the shared face and their side rails meet.
struct Turn {
    v: VertexId,
    mitre: usize,
    shared: usize,
    side: usize,
    /// Where the wider ends on a step, the narrower's crossing of the sharp edge, with its
    /// vertex.
    crossing: Option<(Point3, usize)>,
}

/// Each turn's mitre and vertices, read from the round that has its step, or from either;
/// `None` for a round that ends otherwise, or two steps at one turn.
fn turns(faces: &[BlendFace], shared: FaceId, table: &mut Table) -> Option<Vec<Turn>> {
    let mut ends = Vec::with_capacity(2 * faces.len());
    for f in faces {
        let (on, _) = rails(f, shared)?;
        for (k, e) in f.ends().iter().enumerate() {
            let (v, mitre, step) = turn_end(e)?;
            ends.push((v, mitre, step, on.end_point(k)));
        }
    }
    ends.sort_by_key(|e| e.2.is_none());
    let mut out: Vec<Turn> = Vec::with_capacity(faces.len());
    for (v, mitre, step, x) in ends {
        if out.iter().any(|t| t.v == v) {
            if step.is_some() {
                return None;
            }
            continue;
        }
        let [p, q] = [mitre.over.min(), mitre.over.max()].map(|t| mitre.curve.point(t));
        let far = if (p - x).length() <= (q - x).length() {
            q
        } else {
            p
        };
        let (shared, side) = (table.vertex(x), table.vertex(far));
        let sampled = mitre.sampled.clone();
        out.push(Turn {
            v,
            mitre: table.edge(&mitre.curve, mitre.over, [shared, side], sampled)?,
            shared,
            side,
            crossing: step.map(|s| (s.at, table.vertex(s.at))),
        });
    }
    Some(out)
}

/// The parameter of `curve` over `over` nearest `p`; `None` where it has none.
fn foot(
    curve: &Curve,
    over: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    match curve.invert_within(p, Some(over), budget, cx.stop) {
        Ok(found) => Ok(Some(curve.foot_within(over, p, found).at)),
        Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// A use of `edge` by its pcurve on `surface`, its distance from the edge proved within the
/// tolerance and recorded; `None` where it is not.
fn proved(
    table: &Table,
    edge: usize,
    (surface, pcurve): (&Surface, &Curve2),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<RegionUse>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(e) = table.edges.get(edge) else {
        return Ok(None);
    };
    let on = [(surface, pcurve)];
    match crate::geom::on_surfaces(&on, &e.curve, e.over, tol, budget, cx.stop) {
        Ok(Some(bound)) => Ok(Some(RegionUse {
            bound: Some(bound),
            ..exact(edge, pcurve)
        })),
        Ok(None) => Ok(None),
        Err(e) => refused(e),
    }
}

/// A use of `edge` whose pcurve lifts onto it; its sense is its loop's to set.
fn exact(edge: usize, pcurve: &Curve2) -> RegionUse {
    RegionUse {
        edge,
        sense: Sense::Forward,
        pcurve: Some(pcurve.clone()),
        bound: None,
    }
}

/// A step to write once every round is: its turn, the round it stands beside, the wall, the
/// cut with its edge, and the vertex where the round's own rail reaches the sharp edge.
struct Cut<'a> {
    v: VertexId,
    round: usize,
    step: SideStep<'a>,
    edge: usize,
    wide: usize,
}

/// The rounds `faces` (with their blends and asks), a ring on `shared`, as one lamina with
/// their steps on `walls` (module docs); `None` where a use is not proved within the tolerance
/// or the sheet does not finish.
fn lamina(
    body: &Brep,
    (faces, blends, asks): (&[BlendFace], &[scx_surface::blend::Blend], Vec<usize>),
    walls: &[(FaceId, Surface)],
    shared: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let mut table = Table::default();
    let Some(turns) = turns(faces, shared, &mut table) else {
        return Ok(None);
    };
    let mut region: Vec<RegionFace> = Vec::with_capacity(2 * faces.len());
    let mut sheets: Vec<SheetFace> = Vec::with_capacity(2 * faces.len());
    let mut cuts: Vec<Cut<'_>> = Vec::new();
    // each narrower round's side rail past the sharp edge, by the turn
    let mut run_ons: Vec<(VertexId, usize, &FaceRail)> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        cx.stop.check()?;
        let Some((on, side)) = rails(f, shared) else {
            return Ok(None);
        };
        let mut uses: Vec<RegionUse> = Vec::with_capacity(8);
        // at each end the vertices its two rails end at, and where the side rail crosses the
        // sharp edge before it
        let mut ends = Vec::with_capacity(2);
        for (k, e) in f.ends().iter().enumerate() {
            let Some((v, mitre, step)) = turn_end(e) else {
                return Ok(None);
            };
            let Some(t) = turns.iter().find(|t| t.v == v) else {
                return Ok(None);
            };
            // the two rounds' ribs of the mitre are one curve
            if !(table.edges.get(t.mitre))
                .is_some_and(|x| x.curve == mitre.curve && x.over == mitre.over)
            {
                return Ok(None);
            }
            let by = (f.surface(), &mitre.on_blend);
            let Some(u) = proved(&table, t.mitre, by, budget, cx)? else {
                return Ok(None);
            };
            uses.push(u);
            let Some(step) = step else {
                ends.push((t.shared, t.side, t.crossing.map(|(p, n)| (v, p, n))));
                continue;
            };
            let wide = table.vertex(side.end_point(k));
            let cut = step.cut;
            let Some(edge) = table.edge(&cut.curve, cut.over, [t.side, wide], cut.sampled.clone())
            else {
                return Ok(None);
            };
            let by = (f.surface(), &cut.on_blend);
            let Some(u) = proved(&table, edge, by, budget, cx)? else {
                return Ok(None);
            };
            uses.push(u);
            ends.push((t.shared, wide, None));
            cuts.push(Cut {
                v,
                round: i,
                step,
                edge,
                wide,
            });
        }
        let &[(x0, s0, c0), (x1, s1, c1)] = ends.as_slice() else {
            return Ok(None);
        };
        let Some(edge) = table.edge(on.curve(), on.over(), [x0, x1], None) else {
            return Ok(None);
        };
        uses.push(exact(edge, on.on_blend()));
        // the side rail: on its wall between the sharp edges, run on past each it crosses
        let over = side.over();
        let (mut from, mut to) = ((over.min(), s0), (over.max(), s1));
        let mut pieces = Vec::with_capacity(3);
        if let Some((v, p, n)) = c0 {
            let Some(t) = foot(side.curve(), &over, p, budget, cx)? else {
                return Ok(None);
            };
            pieces.push((Some(v), from, (t, n)));
            from = (t, n);
        }
        if let Some((v, p, n)) = c1 {
            let Some(t) = foot(side.curve(), &over, p, budget, cx)? else {
                return Ok(None);
            };
            pieces.push((Some(v), (t, n), to));
            to = (t, n);
        }
        pieces.push((None, from, to));
        for (past, (t0, a), (t1, b)) in pieces {
            let Some(o) = Extent1d::new(t0, t1).filter(|o| o.length() > 0.0) else {
                return Ok(None);
            };
            let Some(edge) = table.edge(side.curve(), o, [a, b], None) else {
                return Ok(None);
            };
            uses.push(exact(edge, side.on_blend()));
            run_ons.extend(past.map(|v| (v, edge, side)));
        }
        let Some(uses) = loop_order(&uses, &table.edges) else {
            return Ok(None);
        };
        region.push(RegionFace {
            surface: f.surface().clone(),
            uses,
        });
        let bound = (f.rails().iter()).fold(0.0_f64, |m, r| m.max(r.bound().unwrap_or(0.0)));
        sheets.push(SheetFace {
            face: FaceId::from_raw(0),
            edge: f.lead(),
            faces: [on.face(), side.face()],
            over: [on.over().min(), on.over().max()],
            bound,
            basis: f.sampled(),
            chain: i,
            ask: asks.get(i).copied().unwrap_or(0),
            step: None,
        });
    }
    let mut of: Vec<usize> = (0..faces.len()).collect();
    for c in cuts {
        let (Some(&(_, run_on, narrow)), Some(t), Some(wider)) = (
            run_ons.iter().find(|r| r.0 == c.v),
            turns.iter().find(|t| t.v == c.v),
            faces.get(c.round),
        ) else {
            return Ok(None);
        };
        let (Some((_, at)), Some((_, side)), Some((_, surface)), Some(on_face)) = (
            t.crossing,
            rails(wider, shared),
            walls.iter().find(|w| w.0 == c.step.wall),
            c.step.cut.on_face.as_ref(),
        ) else {
            return Ok(None);
        };
        // the sharp edge between the two walls at the turn, from the one round's crossing of
        // it to the other's
        let wall = c.step.wall;
        let Some((sharp, curve, along, on_wall)) = sharp_edge(body, c.v, wall, side.face()) else {
            return Ok(None);
        };
        let mut ts = [0.0; 2];
        for (t, n) in ts.iter_mut().zip([at, c.wide]) {
            let Some(&p) = table.vertices.get(n) else {
                return Ok(None);
            };
            let Some(foot) = foot(&curve, &along, p, budget, cx)? else {
                return Ok(None);
            };
            *t = foot;
        }
        let [t0, t1] = ts;
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)).filter(|o| o.length() > 0.0) else {
            return Ok(None);
        };
        let Some(line) = table.edge(&curve, over, [at, c.wide], None) else {
            return Ok(None);
        };
        let mut uses = Vec::with_capacity(3);
        for (edge, pcurve) in [
            (c.edge, on_face),
            (run_on, narrow.on_support()),
            (line, &on_wall),
        ] {
            let Some(u) = proved(&table, edge, (surface, pcurve), budget, cx)? else {
                return Ok(None);
            };
            uses.push(u);
        }
        let Some(uses) = loop_order(&uses, &table.edges) else {
            return Ok(None);
        };
        region.push(RegionFace {
            surface: surface.clone(),
            uses,
        });
        sheets.push(SheetFace {
            face: FaceId::from_raw(0),
            edge: wider.lead(),
            faces: [wall; 2],
            over: [over.min(), over.max()],
            bound: 0.0,
            basis: None,
            chain: c.round,
            ask: asks.get(c.round).copied().unwrap_or(0),
            step: Some(Step {
                wall,
                side: sharp,
                rail: (narrow.curve().clone(), narrow.on_support().clone()),
            }),
        });
        of.push(c.round);
    }
    let Ok((sheet, ids)) = open_sheet(&table.vertices, table.edges, region, *cx.doc) else {
        return Ok(None);
    };
    for (s, id) in sheets.iter_mut().zip(ids) {
        s.face = id;
    }
    Ok(Some(CreaseSheet {
        body: sheet,
        faces: sheets,
        bend: Bend::Convex,
        ends: Vec::new(),
        across: None,
        curved: Vec::new(),
        middle: None,
        blends: of.iter().filter_map(|&i| blends.get(i).cloned()).collect(),
        spent: None,
        filled: None,
        stops: false,
        run_on: false,
    }))
}

/// The one edge at `v` between `wall` and the face `other`: its curve, its interval and its
/// pcurve on `wall`; `None` where there is none or more than one.
fn sharp_edge(
    body: &Brep,
    v: VertexId,
    wall: FaceId,
    other: FaceId,
) -> Option<(EdgeId, Curve, Extent1d, Curve2)> {
    let mut found = body.vertex(v)?.edges().filter(|e| {
        let on = |f: FaceId| e.fins().any(|x| x.face == f);
        on(wall) && on(other)
    });
    let (Some(e), None) = (found.next(), found.next()) else {
        return None;
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let on_wall = e.uses_on(|f| f.id() == wall).next()?;
    let scx_brep::UseGeom::Pcurve { curve: pcurve, .. } = &on_wall.record().geom else {
        return None;
    };
    Some((e.id(), curve.clone(), *interval, pcurve.clone()))
}
