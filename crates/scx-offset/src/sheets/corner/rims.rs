// Written for solidcorex. Apache-2.0.
//! A ball's rim, whole or from one corner to another, and the walls' edges along it, cut at the same
//! places.
//!
//! Where a flat cut of a ball moves, the ball's seam meets the new rim elsewhere, at other places than
//! it met the old one or at none, and a pole may come into the face or leave it. So the ball's side
//! of the rim need not have as many edges as the walls' side, nor begin where they do: the two can't be
//! matched edge by edge. A vertex another edge ends at (the seam, a pole, the line between two walls)
//! stays and cuts the other side too; any other was put there by the old seam and goes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Refusal, VertexId};
use scx_check::CheckError;
use scx_curve::circle_gap::same_circle;
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_stitch::Seam;
use scx_surface::Surface;

use super::{
    Met, NotJoined, OffsetSheetsError, Said, absent, defect, fail, foot_on, pay, points, recut,
    sheet,
};
use crate::faces::FaceOffset;
use crate::sheets::DefectCause;

/// The sharp edges of a ball's sheet that lie on one circle.
pub(super) struct Rim {
    /// The ball's sheet.
    ball: usize,
    /// The sharp edges it is made of, each by its place in the list, with the ball's side of it.
    pub(super) edges: Vec<(usize, usize)>,
}

/// The edges of `sheet`'s boundary that lie on `on`, a circle, to `sew`.
fn pieces(
    sheet: &Brep,
    on: &Circle,
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, OffsetSheetsError> {
    pay(budget, stop, sheet.edges().len())?;
    Ok(sheet
        .edges()
        .filter(|e| e.fins().len() == 1)
        .filter(|e| circle(e.shape()).is_some_and(|c| same_circle(&c, on, sew)))
        .map(scx_brep::Edge::id)
        .collect())
}

fn circle(shape: &EdgeShape) -> Option<Circle> {
    match shape {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some(*c),
        _ => None,
    }
}

/// The circle the edge `e` of `sheet` lies on.
fn circle_of(sheet: &Brep, e: EdgeId) -> Result<Option<Circle>, OffsetSheetsError> {
    Ok(circle(sheet.edge(e).ok_or_else(absent)?.shape()))
}

/// The balls' rims among the `sharp` edges, read before any is moved: each on one circle.
pub(super) fn read(
    sheets: &[Brep],
    made: &[FaceOffset],
    sharp: &[(Met, [EdgeId; 2])],
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Rim>, OffsetSheetsError> {
    let mut on: BTreeMap<usize, BTreeMap<EdgeId, (usize, usize)>> = BTreeMap::new();
    for (n, (met, edges)) in sharp.iter().enumerate() {
        pay(budget, stop, 1)?;
        for (side, (&k, &e)) in met.sheets.iter().zip(edges).enumerate() {
            let surface = &made.get(k).ok_or_else(absent)?.offset.surface;
            if matches!(surface, Surface::Sphere(_)) {
                on.entry(k).or_default().insert(e, (n, side));
            }
        }
    }
    let mut taken = BTreeSet::new();
    let mut rims = Vec::new();
    for (ball, mut left) in on {
        while let Some((e, _)) = left.first_key_value() {
            let Some(c) = circle_of(sheet(sheets, ball)?, *e)? else {
                left.pop_first();
                continue;
            };
            let all = pieces(sheet(sheets, ball)?, &c, sew, budget, stop)?;
            let mut edges: Vec<_> = all.iter().filter_map(|e| left.remove(e)).collect();
            if edges.is_empty() {
                // (a circle too small to be told from itself by its own measure)
                left.pop_first();
                continue;
            }
            // (a rim of two balls is read once)
            edges.retain(|&(n, _)| taken.insert(n));
            if !edges.is_empty() {
                rims.push(Rim { ball, edges });
            }
        }
    }
    Ok(rims)
}

/// How many of `edges`' ends stand at each vertex.
fn ends(
    sheet: &Brep,
    edges: &BTreeSet<EdgeId>,
) -> Result<BTreeMap<VertexId, usize>, OffsetSheetsError> {
    let mut at = BTreeMap::new();
    for &e in edges {
        for v in sheet.edge(e).ok_or_else(absent)?.geometry().ends {
            *at.entry(v).or_insert(0) += 1;
        }
    }
    Ok(at)
}

/// One side of a rim: a sheet and its edges along it.
struct Side {
    sheet: usize,
    edges: BTreeSet<EdgeId>,
    /// The vertices nothing but two of those edges ends at.
    free: Vec<(VertexId, Point3)>,
    /// Where the others stand.
    held: Vec<Point3>,
}

impl Side {
    fn read(
        sheets: &[Brep],
        k: usize,
        on: &Circle,
        sew: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetSheetsError> {
        let body = sheet(sheets, k)?;
        let edges = pieces(body, on, sew, budget, stop)?;
        let mut side = Self {
            sheet: k,
            free: Vec::new(),
            held: Vec::new(),
            edges,
        };
        for (v, n) in ends(body, &side.edges)? {
            let vertex = body.vertex(v).ok_or_else(absent)?;
            if n == 2 && vertex.edges().all(|e| side.edges.contains(&e.id())) {
                side.free.push((v, vertex.point()));
            } else {
                side.held.push(vertex.point());
            }
        }
        Ok(side)
    }

    /// The sheet with these edges cut at `at` and nowhere else, and what that changed; `None` where that can't be done.
    fn cut(
        &self,
        sheets: &[Brep],
        at: &[Point3],
        sew: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Brep, Changes)>, OffsetSheetsError> {
        let before = sheet(sheets, self.sheet)?;
        let near = |p: Point3, q: Point3| (p - q).length() <= sew;
        let mut draft = before.edit();
        for &e in &self.edges {
            pay(budget, cx.stop, at.len())?;
            let edge = before.edge(e).ok_or_else(absent)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let mut own = Vec::with_capacity(2);
            for v in edge.geometry().ends {
                own.push(before.vertex(v).ok_or_else(absent)?.point());
            }
            let mut cuts = Vec::new();
            for &p in at {
                if own.iter().any(|&q| near(p, q)) {
                    continue;
                }
                let foot = foot_on(curve, interval, p, budget, cx.stop)?;
                cuts.extend(foot.filter(|&(_, off)| off <= sew).map(|(t, _)| t));
            }
            cuts.sort_by(f64::total_cmp);
            // perf: a cut reads the loops of its edge's one face
            pay(budget, cx.stop, before.edges().len())?;
            draft
                .split_edge_at(e, &cuts)
                .map_err(|c| defect(DefectCause::Cut(c)))?;
        }
        let mut kept = BTreeMap::new();
        for &(v, p) in &self.free {
            pay(budget, cx.stop, before.edges().len())?;
            if at.iter().any(|&q| near(p, q)) {
                continue;
            }
            let (proofs, limit) = (cx.settings.proofs, budget.limit());
            match draft.join_curves_at_kept(v, cx.doc, proofs, &mut kept, budget) {
                Ok(_) => {}
                Err(Refusal::Exhausted(_)) => {
                    return Err(OffsetSheetsError::Check(CheckError::Exhausted { limit }));
                }
                Err(Refusal::Stopped) => {
                    return Err(OffsetSheetsError::Check(CheckError::Cancelled));
                }
                Err(_) => return Ok(None),
            }
        }
        let made = draft
            .finish(cx.doc)
            .map_err(|u| defect(DefectCause::Finish(u.cause)))?;
        Ok(Some(made))
    }
}

/// Cuts both sides of `rim`, as moved, at the same places. Given are the pairs of edges that are now
/// one, the ball's first, each with one of the sharp edges between the same two faces. Where a rim ends
/// at corners and one side runs on past the other's, what is past it stays that side's own. What the
/// matings `said` is told of the edges as they are then.
pub(super) fn match_up(
    rim: &Rim,
    sheets: &mut [Brep],
    sharp: &[(Met, [EdgeId; 2])],
    said: &mut [Said],
    sew: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(Met, Seam)>, OffsetSheetsError> {
    let mut walls: BTreeMap<usize, &Met> = BTreeMap::new();
    let mut first = None;
    for &(n, side) in &rim.edges {
        pay(budget, cx.stop, 1)?;
        let (met, edges) = sharp.get(n).ok_or_else(absent)?;
        let [one, two] = met.sheets;
        walls.insert(if side == 0 { two } else { one }, met);
        let e = *edges.get(side).ok_or_else(absent)?;
        first = first.or(Some((met, e)));
    }
    let (met, e) = first.ok_or_else(absent)?;
    let apart = || fail(met.edge, met.faces, NotJoined::Edges);
    let on = circle_of(sheet(sheets, rim.ball)?, e)?.ok_or_else(apart)?;
    let mut sides = vec![Side::read(sheets, rim.ball, &on, sew, budget, cx.stop)?];
    for &k in walls.keys() {
        sides.push(Side::read(sheets, k, &on, sew, budget, cx.stop)?);
    }
    let mut at: Vec<Point3> = Vec::new();
    for &p in sides.iter().flat_map(|s| &s.held) {
        pay(budget, cx.stop, at.len())?;
        if at.iter().all(|&q| (p - q).length() > sew) {
            at.push(p);
        }
    }
    if at.is_empty() {
        let any = sides.first().and_then(|s| s.free.first());
        at.push(any.ok_or_else(apart)?.1);
    }
    for side in &sides {
        let cut = side.cut(sheets, &at, sew, budget, cx)?;
        let (made, changes) = cut.ok_or_else(apart)?;
        recut(said, side.sheet, &changes, &made, budget, cx.stop)?;
        *sheets.get_mut(side.sheet).ok_or_else(absent)? = made;
    }
    let mut left = pieces(sheet(sheets, rim.ball)?, &on, sew, budget, cx.stop)?;
    // A rim with corners ends there, and a side may run on past the other's end; a closed one may not.
    let closed = ends(sheet(sheets, rim.ball)?, &left)?
        .values()
        .all(|&n| n == 2);
    let mut pairs = Vec::new();
    for (&k, &met) in &walls {
        let mut shared = false;
        for b in pieces(sheet(sheets, k)?, &on, sew, budget, cx.stop)? {
            let [p, mid, q] = points(sheet(sheets, k)?, b)?.ok_or_else(absent)?;
            let mut one = None;
            for &a in &left {
                let edge = sheet(sheets, rim.ball)?.edge(a).ok_or_else(absent)?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                if foot_on(curve, interval, mid, budget, cx.stop)?.is_some_and(|f| f.1 <= sew) {
                    one = Some(a);
                    break;
                }
            }
            let a = match one {
                Some(a) => a,
                None if closed => return Err(apart()),
                None => continue,
            };
            let [r, _, s] = points(sheet(sheets, rim.ball)?, a)?.ok_or_else(absent)?;
            // (both came of the same edges of the body, so they run the same way)
            if (p - r).length() > sew || (q - s).length() > sew {
                return Err(apart());
            }
            left.remove(&a);
            let met = Met {
                sheets: [rim.ball, k],
                ..met.clone()
            };
            let seam = Seam {
                sheets: [rim.ball, k],
                edges: [a, b],
            };
            pairs.push((met, seam));
            shared = true;
        }
        if !shared {
            return Err(fail(met.edge, met.faces, NotJoined::Edges));
        }
    }
    if closed && !left.is_empty() {
        return Err(apart());
    }
    Ok(pairs)
}
