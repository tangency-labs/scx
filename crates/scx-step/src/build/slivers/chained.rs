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
//! Decided as a sliver is, from the file's geometry before any edge is made, with every proof
//! certified: each vertex between two edges of the chain has its foot on the one edge, nearer
//! than the document's zone and in order, and each edge of the chain runs alongside the piece of
//! the one edge between its vertices' feet ([`alongside`]). A face as wide as the zone stays.
//!
//! Its number stays unused ([`Built::face_numbers`](crate::Built::face_numbers)) where 0.8.0 had
//! it in the body.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::part42::geom as file;
use scx_stitch::{Run, alongside};

use super::{FileFace, FileFaces, Reading, Use};
use crate::geom::{self, bounded};
use crate::import::{BuildError, Note};

/// How many vertices of its loop a face may ask about, an edge of it: a loop with many edges on
/// one line or circle would ask each of them about most of the others. A face that needs more is
/// kept as it is.
const ASKED_PER_EDGE: usize = 64;

/// How many control points are read for one unit of the budget.
const POLES_A_UNIT: usize = 64;

/// What the faces of a body are asked with: the zone, the budget and the stop, and where the
/// points of each curve lie that was asked, so that its control points are read once however many
/// edges run on it.
struct Asked<'a> {
    zone: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
    lie: BTreeMap<u64, Lie>,
}

impl Asked<'_> {
    /// Charges `n` steps before they are taken; `None` where the budget or the caller ends the
    /// question. A budget once spent stays so, and a stop once set: every later step ends too.
    fn pay(&mut self, n: usize) -> Option<()> {
        self.stop.check().ok()?;
        self.budget.charge(n as u64).ok()
    }

    /// Charges a walk over `poles` control points.
    fn pay_poles(&mut self, poles: usize) -> Option<()> {
        self.pay(1 + poles.div_ceil(POLES_A_UNIT))
    }

    /// Looks at the stop in a walk that is paid for, `k` the item's place in it.
    fn poll(&self, k: usize) -> Option<()> {
        geom::poll(k, self.stop).ok()
    }
}

/// Where the points of a curve that is no line can lie.
#[derive(Clone, Copy)]
enum Lie {
    /// Nowhere: the curve cannot be read here.
    Nowhere,
    /// On a circle: its centre, its axis and its radius.
    Circle(Point3, Vec3, f64),
    /// In the box of a spline's control points.
    Within([f64; 3], [f64; 3]),
    /// Anywhere: nothing is asked of the curve's kind.
    Anywhere,
}

impl Lie {
    /// That of `curve`, whose control points are paid for.
    fn of(curve: &Curve, ask: &Asked<'_>) -> Option<Self> {
        Some(match curve {
            Curve::Circle(c) => {
                let frame = c.frame();
                Self::Circle(frame.origin(), frame.z().as_vec(), c.radius().mm())
            }
            Curve::Nurbs(n) => {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for (k, p) in n.points().iter().enumerate() {
                    ask.poll(k)?;
                    for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
                        *l = l.min(*x);
                        *h = h.max(*x);
                    }
                }
                Self::Within(lo, hi)
            }
            _ => Self::Anywhere,
        })
    }

    /// Whether `p` can lie within `near` of the curve.
    fn holds(&self, p: Point3, near: f64) -> bool {
        match self {
            Self::Nowhere => false,
            Self::Circle(o, up, radius) => {
                let v = p - *o;
                let high = v.dot(*up);
                high.abs() <= near && ((v - *up * high).length() - radius).abs() <= near
            }
            Self::Within(lo, hi) => (p.to_array().iter().zip(lo.iter().zip(hi)))
                .all(|(x, (l, h))| l - near <= *x && *x <= h + near),
            Self::Anywhere => true,
        }
    }
}

/// A curve that cannot be read here.
struct NoCurve;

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
    /// out has made one with another or taken away. Each face, each edge of a loop that is asked
    /// about and each control point of its curves is charged before it is read.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] where `budget` was spent, here or before, and
    /// [`BuildError::Cancelled`] once `stop` is set: which faces go is then not known.
    pub(in crate::build) fn chained_slivers(
        &mut self,
        body: &FileFaces,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BuildError> {
        let mut ask = Asked {
            zone,
            budget,
            stop,
            lie: BTreeMap::new(),
        };
        let ended = |ask: &mut Asked<'_>, n: usize| {
            ask.stop.check().map_err(|_| BuildError::Cancelled)?;
            ask.budget.charge(n as u64).map_err(BuildError::Exhausted)
        };
        ended(&mut ask, self.joins.merged.len())?;
        // The edges that stand for another: made one with one, or in its chain.
        let mut kept: BTreeSet<u64> = self.joins.merged.values().map(|(e, _)| *e).collect();
        for face in &body.faces {
            ended(&mut ask, 1)?;
            let Some(c) = self.chained(body, face, &kept, &mut ask) else {
                continue;
            };
            kept.extend(c.chain.iter().map(|&(e, _)| e));
            self.joins.dropped.insert(face.entity);
            self.joins.numbered.insert(face.entity);
            self.joins.notes.push(Note::SliverDropped {
                face: face.entity,
                pairs: c.chain.len(),
            });
            self.joins.chained.insert(c.gone, c.chain);
        }
        // The last face may have ended early.
        ended(&mut ask, 0)
    }

    /// The edge of `face` that all its others run along, where there is one: on a plane, a
    /// cylinder or a cone (where a loop bounds only what lies between its edges), one loop of
    /// three edges or more, each used by one other face, the one edge's not one of the
    /// chain's, and none taken by another face left out. `None` also where the budget or the stop
    /// ended the question.
    fn chained(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        kept: &BTreeSet<u64>,
        ask: &mut Asked<'_>,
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
        ask.pay(es.len())?;
        let mut ways = Vec::with_capacity(es.len());
        for (k, &(e, forward)) in es.iter().enumerate() {
            ask.poll(k)?;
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
        ask.pay(n)?;
        let mut met = BTreeSet::new();
        for (k, w) in ways.iter().enumerate() {
            ask.poll(k)?;
            if ways.get((k + 1) % n).map(|w| w[0]) != Some(w[1]) || !met.insert(w[0]) {
                return None;
            }
        }
        ask.pay(n)?;
        let mut at = Vec::with_capacity(n);
        let mut size = 0.0_f64;
        for (k, w) in ways.iter().enumerate() {
            ask.poll(k)?;
            let p = self.vertex_at(w[0])?;
            size = p.to_array().into_iter().map(f64::abs).fold(size, f64::max);
            at.push(p);
        }
        // A face exactly as wide as the zone stays: only one narrower by more than the rounding
        // of its places is left out.
        let rounding = 2.0 * rounding_of_copies(size).mm();
        if rounding >= ask.zone / 16.0 {
            return None;
        }
        let under = (ask.zone - rounding).next_down();
        let vertex = |j: usize| at.get(j % n).copied();
        // The edges with their ends farthest apart first: on a line, or on an arc of up to half a
        // turn, the one that all the others run along is the first.
        ask.pay(n)?;
        let mut order: Vec<(f64, usize)> = Vec::with_capacity(n);
        for k in 0..n {
            ask.poll(k)?;
            order.push(((vertex(k + 1)? - vertex(k)?).length(), k));
        }
        order.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut left = ASKED_PER_EDGE.saturating_mul(n);
        for (_, k) in order {
            // perf: every loop of three edges or more is asked. The vertices the chain passes
            // lie on the one edge, which nearly every edge of a face with an inside fails at
            // the first of them, a straight one without its curve being read.
            let &(gone, forward) = es.get(k)?;
            let ends = [vertex(k)?, vertex(k + 1)?];
            let between = (2..n).filter_map(|j| vertex(k + j));
            if !self.passes(gone, ends, between, &mut left, ask)? {
                continue;
            }
            // The rest of the loop runs from the edge's end in it to its start.
            ask.pay(n)?;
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
            let mut apart = true;
            for (k, &(e, _)) in chain.iter().enumerate() {
                ask.poll(k)?;
                apart = (body.across(e, own)).is_some_and(|other| other != one && other != itself);
                if !apart {
                    break;
                }
            }
            if apart && self.runs_along(gone, &chain, under, ask).is_some() {
                return Some(Chained { gone, chain });
            }
        }
        None
    }

    /// Whether the points `at` can lie within the zone of the edge between `ends`: on the line
    /// through them, on its whole circle, or in the box of a spline's control points. `true`
    /// where nothing is asked of the curve's kind, and `false` where the curve cannot be read
    /// here. No proof ([`Self::runs_along`] is), so that it is asked wider than the zone: the
    /// ends of a line are only within it themselves. The edge and each point asked are charged,
    /// each point taken from `left`, what the face may still ask; `None` where either is spent.
    fn passes(
        &mut self,
        edge: u64,
        [start, end]: [Point3; 2],
        at: impl IntoIterator<Item = Point3>,
        left: &mut usize,
        ask: &mut Asked<'_>,
    ) -> Option<bool> {
        ask.pay(1)?;
        let near = 4.0 * ask.zone;
        let of = self.ex.get(edge).and_then(|e| {
            let of = e.record("EDGE_CURVE")?.get(3)?.as_ref_id()?;
            Some((of, self.ex.get(of)?.has("LINE")))
        });
        let Some((of, straight)) = of else {
            return Some(false);
        };
        let line = if straight {
            let Some((_, along)) = (end - start).length_and_unit() else {
                return Some(false);
            };
            Some(along.as_vec())
        } else {
            None
        };
        let lie = match line {
            Some(_) => Lie::Anywhere,
            None => self.lie_of(of, ask)?,
        };
        for p in at {
            *left = left.checked_sub(1)?;
            ask.pay(1)?;
            let lies = match line {
                Some(along) => (p - start).cross(along).length() <= near,
                None => lie.holds(p, near),
            };
            if !lies {
                return Some(false);
            }
        }
        Some(true)
    }

    /// The curve entity `of`, paid for before any of it is read: by the lengths of its lists as
    /// they are written, those below a trim or a copy included, whether or not they are right
    /// ([`Reader::curve_paid`](scx_p21::part42::read::Reader::curve_paid)); a locally refined one
    /// is charged as it is made an ordinary one. [`NoCurve`] where it cannot be read here, and
    /// `None` where the budget or the stop ended it.
    fn paid_curve(
        &mut self,
        of: u64,
        ask: &mut Asked<'_>,
    ) -> Option<Result<Arc<file::Curve>, NoCurve>> {
        ask.pay(0)?;
        let given = (self.locals).offer(self.ex, &mut self.reader, of, ask.budget, ask.stop);
        if given.is_err() {
            ask.pay(0)?;
            return Some(Err(NoCurve));
        }
        let read = self.reader.curve_paid(of, ask.budget, ask.stop).ok()?;
        Some(read.map_err(|_| NoCurve))
    }

    /// Where the points of the curve entity `of` can lie, worked out the first time it is asked:
    /// what is read of it is charged before, and its control points once more to make a curve of
    /// them.
    fn lie_of(&mut self, of: u64, ask: &mut Asked<'_>) -> Option<Lie> {
        if let Some(&lie) = ask.lie.get(&of) {
            return Some(lie);
        }
        let read = self.paid_curve(of, ask)?;
        ask.pay_poles(read.as_ref().map_or(0, |c| bounded::drawn_with(c)))?;
        let lie = match read.map(|c| geom::edge_curve(&c)) {
            Ok(Ok((curve, _))) => Lie::of(&curve, ask)?,
            _ => Lie::Nowhere,
        };
        ask.lie.insert(of, lie);
        Some(lie)
    }

    /// Reads `edge`'s curve, paid for, and charges its control points, of which each reading of the
    /// edge makes its curve anew.
    fn pay_edge(&mut self, edge: u64, ask: &mut Asked<'_>) -> Option<()> {
        let of = (self.ex.get(edge)?.record("EDGE_CURVE")?.get(3)?).as_ref_id()?;
        let read = self.paid_curve(of, ask)?.ok()?;
        ask.pay_poles(bounded::drawn_with(&read))
    }

    /// `Some` where the edges of `chain`, from the start of `edge` to its end, are certified to
    /// run alongside it within `zone` (here less than the document's), each along the piece of it
    /// between its vertices' feet.
    fn runs_along(
        &mut self,
        edge: u64,
        chain: &[(u64, bool)],
        zone: f64,
        ask: &mut Asked<'_>,
    ) -> Option<()> {
        self.pay_edge(edge, ask)?;
        let (curve, [s, t], same) = self.edge_feet(edge, ask.budget, ask.stop)?;
        let over = Extent1d::new(s, t)?;
        // The edge from its start to its end, at the parameters its chain's vertices have on it.
        let mut cuts = vec![if same { s } else { t }];
        for &(e, against) in chain.iter().take(chain.len().checked_sub(1)?) {
            ask.pay(1)?;
            let [a, z] = self.ends_of(e)?;
            let p = self.vertex_at(if against { a } else { z })?;
            let foot = curve.invert_within(p, Some(&over), ask.budget, ask.stop);
            let Inversion::Inside(foot) = foot.ok()? else {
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
            // A piece holds a copy of the one edge's curve.
            self.pay_edge(edge, ask)?;
            self.pay_edge(e, ask)?;
            let piece = Run::new(curve.clone(), piece, same)?;
            let run = self.run(e, ask.budget, ask.stop)?;
            if !alongside(&run, &piece, against, zone, ask.budget, ask.stop) {
                return None;
            }
        }
        Some(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests;
