// Written for solidcorex. Apache-2.0.
//! Faces of no width between one edge and a chain of others left out: a sliver
//! ([`Reading::slivers`]) with one of its two sides in several edges.
//!
//! Some writers close a face with one edge where the face beside it has the same line in two or
//! more, and put a face between them that holds nothing: its loop runs out along the one edge
//! and back along the others. Kept, the solid has a face with no inside, which has no box, no
//! mass and no normal of its own. It is left out, and the face across the one edge is bounded
//! by the others.
//!
//! Decided as a sliver is, from the file's geometry before any edge is made, at the document's
//! zone, with every proof certified: each vertex between two edges of the chain has its foot
//! on the one edge, within the zone and in order, and each edge of the chain runs alongside
//! the piece of the one edge between its vertices' feet ([`alongside`]).

use std::collections::BTreeSet;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_num::vector3d::Point3;
use scx_stitch::{Run, alongside};

use super::{FileFace, FileFaces, Reading, Use};
use crate::import::Note;

/// How many vertices of its loop a face may ask about, an edge of it: a loop with many edges on
/// one line or circle would ask each of them about most of the others. A face that needs more is
/// kept as it is.
const ASKED_PER_EDGE: usize = 64;

/// One edge of a face to leave out, and the edges that stand for it: from its start to its end,
/// each with whether it runs against it.
struct Chained {
    gone: u64,
    chain: Vec<(u64, bool)>,
}

impl Reading<'_> {
    /// Leaves out each face of `body` that is one edge and a chain of others along it
    /// ([`Self::chained`]), the edge made the chain ([`Joins::chained`](super::super::Joins)),
    /// each noted ([`Note::SliverDropped`]). Asked last, of the edges that no other face left
    /// out has made one with another or taken away.
    pub(in crate::build) fn chained_slivers(
        &mut self,
        body: &FileFaces,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        // The edges that stand for another: made one with one, or in its chain.
        let mut kept: BTreeSet<u64> = self.joins.merged.values().map(|(e, _)| *e).collect();
        for face in &body.faces {
            let Some(c) = self.chained(body, face, &kept, zone, budget, stop) else {
                continue;
            };
            kept.extend(c.chain.iter().map(|&(e, _)| e));
            self.joins.dropped.insert(face.entity);
            self.joins.notes.push(Note::SliverDropped {
                face: face.entity,
                pairs: c.chain.len(),
            });
            self.joins.chained.insert(c.gone, c.chain);
        }
    }

    /// The edge of `face` that all its others run along, where there is one: on a plane, a
    /// cylinder or a cone (where a loop bounds only what lies between its edges), one loop of
    /// three edges or more, each used by one other face, the one edge's not one of the
    /// chain's, and none taken by another face left out.
    fn chained(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        kept: &BTreeSet<u64>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Chained> {
        if self.joins.dropped.contains(&face.entity)
            || !matches!(
                face.kind.as_str(),
                "PLANE" | "CYLINDRICAL_SURFACE" | "CONICAL_SURFACE"
            )
        {
            return None;
        }
        let (own, es) = body.only_loop(face)?;
        if es.len() < 3 {
            return None;
        }
        // Each use's vertices, the way the loop runs, and the vertices' points.
        let mut ways = Vec::with_capacity(es.len());
        for &(e, forward) in es {
            let taken = self.joins.collapsed.contains(&e)
                || self.joins.cut.contains(&e)
                || self.joins.merged.contains_key(&e)
                || self.joins.chained.contains_key(&e)
                || kept.contains(&e);
            let [a, z] = self.ends_of(e)?;
            if taken || a == z {
                return None;
            }
            ways.push(if forward { [a, z] } else { [z, a] });
        }
        // Once round, through each vertex once.
        let n = es.len();
        let met: BTreeSet<u64> = ways.iter().map(|w| w[0]).collect();
        let round =
            (0..n).all(|k| ways.get(k).map(|w| w[1]) == ways.get((k + 1) % n).map(|w| w[0]));
        if met.len() != n || !round {
            return None;
        }
        let at: Vec<Point3> = ways
            .iter()
            .map(|w| self.vertex_at(w[0]))
            .collect::<Option<_>>()?;
        let vertex = |j: usize| at.get(j % n).copied();
        // The edges with their ends farthest apart first: on a line, or on an arc of up to half a
        // turn, the one that all the others run along is the first.
        let mut order: Vec<(f64, usize)> = (0..n)
            .filter_map(|k| Some(((vertex(k + 1)? - vertex(k)?).length(), k)))
            .collect();
        order.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut left = ASKED_PER_EDGE.saturating_mul(n);
        for (_, k) in order {
            if stop.is_set() {
                return None;
            }
            // perf: every loop of three edges or more is asked. The vertices the chain passes
            // lie on the one edge, which nearly every edge of a face with an inside fails at
            // the first of them, a straight one without its curve being read.
            let &(gone, forward) = es.get(k)?;
            let ends = [vertex(k)?, vertex(k + 1)?];
            let between = (2..n).filter_map(|j| vertex(k + j));
            if !self.passes(gone, ends, between, zone, &mut left, budget)? {
                continue;
            }
            // The rest of the loop runs from the edge's end in it to its start.
            let rest: Vec<Use> = (1..n)
                .filter_map(|j| es.get((k + j) % n).copied())
                .collect();
            // As the edge itself runs, from its start: against the loop where the loop runs it
            // forward.
            let chain: Vec<(u64, bool)> = if forward {
                rest.iter().rev().copied().collect()
            } else {
                rest.iter().map(|&(e, f)| (e, !f)).collect()
            };
            let itself = body.loops.get(own)?.face;
            let Some(one) = body.across(gone, own).filter(|one| *one != itself) else {
                continue;
            };
            let apart = chain.iter().all(|&(e, _)| {
                body.across(e, own)
                    .is_some_and(|other| other != one && other != itself)
            });
            if apart && self.runs_along(gone, &chain, zone, budget, stop).is_some() {
                return Some(Chained { gone, chain });
            }
        }
        None
    }

    /// Whether the points `at` can lie within `zone` of the edge between `ends`: on the line
    /// through them, on its whole circle, or in the box of a spline's control points. `true`
    /// where nothing is asked of the curve's kind, and `false` where the curve cannot be read
    /// here. No proof ([`Self::runs_along`] is), so that it is asked wider than the zone: the
    /// ends of a line are only within it themselves. Each point asked is charged to `budget` and
    /// taken from `left`, what the face may still ask; `None` where either is spent.
    fn passes(
        &mut self,
        edge: u64,
        [start, end]: [Point3; 2],
        at: impl IntoIterator<Item = Point3>,
        zone: f64,
        left: &mut usize,
        budget: &mut Budget,
    ) -> Option<bool> {
        let near = 4.0 * zone;
        let all = |lies: &dyn Fn(Point3) -> bool| {
            for p in at {
                *left = left.checked_sub(1)?;
                budget.charge(1).ok()?;
                if !lies(p) {
                    return Some(false);
                }
            }
            Some(true)
        };
        let of = self.ex.get(edge).and_then(|e| {
            let of = e.record("EDGE_CURVE")?.get(3)?.as_ref_id()?;
            Some((of, self.ex.get(of)?.has("LINE")))
        });
        let Some((of, straight)) = of else {
            return Some(false);
        };
        if straight {
            let Some((_, along)) = (end - start).length_and_unit() else {
                return Some(false);
            };
            return all(&|p| (p - start).cross(along.as_vec()).length() <= near);
        }
        let Ok((curve, _)) = (self.reader.curve(of))
            .map_err(drop)
            .and_then(|read| crate::geom::edge_curve(&read).map_err(drop))
        else {
            return Some(false);
        };
        match &curve {
            Curve::Circle(c) => {
                let (o, up) = (c.frame().origin(), c.frame().z().as_vec());
                all(&|p| {
                    let v = p - o;
                    let high = v.dot(up);
                    high.abs() <= near && ((v - up * high).length() - c.radius().mm()).abs() <= near
                })
            }
            Curve::Nurbs(n) => {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for p in n.points() {
                    for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
                        *l = l.min(*x);
                        *h = h.max(*x);
                    }
                }
                all(&|p| {
                    (p.to_array().iter().zip(lo.iter().zip(&hi)))
                        .all(|(x, (l, h))| l - near <= *x && *x <= h + near)
                })
            }
            _ => all(&|_| true),
        }
    }

    /// `Some` where the edges of `chain`, from the start of `edge` to its end, are certified to
    /// run alongside it within `zone`, each along the piece of it between its vertices' feet.
    fn runs_along(
        &mut self,
        edge: u64,
        chain: &[(u64, bool)],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<()> {
        let (curve, [s, t], same) = self.edge_feet(edge, budget, stop)?;
        let over = Extent1d::new(s, t)?;
        // The edge from its start to its end, at the parameters its chain's vertices have on it.
        let mut cuts = vec![if same { s } else { t }];
        for &(e, against) in chain.iter().take(chain.len().checked_sub(1)?) {
            let [a, z] = self.ends_of(e)?;
            let p = self.vertex_at(if against { a } else { z })?;
            let Inversion::Inside(foot) = curve.invert_within(p, Some(&over), budget, stop).ok()?
            else {
                return None;
            };
            if foot.distance > zone {
                return None;
            }
            cuts.push(foot.at);
        }
        cuts.push(if same { t } else { s });
        for (&(e, against), cut) in chain.iter().zip(cuts.windows(2)) {
            let &[from, to] = cut else {
                return None;
            };
            // In order: each piece runs the edge's way ([`Run::new`] takes no other).
            let piece = if same { [from, to] } else { [to, from] };
            let piece = Run::new(curve.clone(), piece, same)?;
            let run = self.run(e, budget, stop)?;
            if !alongside(&run, &piece, against, zone, budget, stop) {
                return None;
            }
        }
        Some(())
    }
}
