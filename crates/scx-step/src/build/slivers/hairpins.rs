// Written for solidcorex. Apache-2.0.
//! Walls no wider than the file's allowance left out (the pin's `Assembly::drop_hairpin_faces`,
//! solidcore#3292, T-24).
//!
//! Some writers leave a wall where an outline runs out and back along itself: a face of one
//! loop whose two open edges are the same curve over the same interval between the same two
//! vertices (its two sides one line), its other edges closed on their vertex with curves that
//! stay within the allowance of it (the wall's ends). Kept, the face runs along one line both
//! ways and the shell cannot be oriented. It is left out: its closed edges drop out of every
//! other loop (a face they alone bound, the wall's cap, goes too; a hole of nothing else goes
//! with them, an outer bound of nothing else stays whole), and its two sides, each then used
//! by one face, are one edge.
//!
//! The pin samples each closed edge at 33 points against its file tolerance; here the whole
//! curve is proved within the allowance of its vertex ([`Curve::stays_within`]), and a curve
//! that proof does not settle keeps the face as written.

use std::collections::{BTreeMap, BTreeSet};

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;

use super::{FileFaces, Reading, Use};
use crate::import::Note;

/// The loop of a wall to leave out: the side kept, the side made it and whether that one runs
/// against it, and the closed edges at its ends.
struct Hairpin {
    kept: u64,
    gone: u64,
    against: bool,
    ends: Vec<u64>,
}

impl Reading<'_> {
    /// Leaves out each wall of `body` no wider than `allowance` ([`Self::hairpin`]), and each
    /// face its closed ends alone bound, its two sides made one ([`Note::HairpinDropped`]).
    pub(in crate::build) fn hairpins(
        &mut self,
        body: &FileFaces,
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        // Each loop is read once, whichever faces it bounds: a wall by its loop alone.
        let mut read: BTreeMap<usize, Option<Hairpin>> = BTreeMap::new();
        let mut walls = Vec::new();
        for face in body.listed.iter().filter_map(|&k| body.faces.get(k)) {
            let &[l] = face.loops.as_slice() else {
                continue;
            };
            if face.points || self.joins.dropped.contains(&face.entity) {
                continue;
            }
            let Some(lp) = body.loops.get(l) else {
                continue;
            };
            let wall = read
                .entry(l)
                .or_insert_with(|| self.hairpin(&lp.uses, allowance, budget, stop));
            if wall.is_some() {
                walls.push((face.entity, l));
            }
        }
        if walls.is_empty() {
            return;
        }
        let cut: BTreeSet<u64> = (read.values().flatten())
            .flat_map(|h| h.ends.iter().copied())
            .collect();
        let gone: BTreeSet<u64> = walls.iter().map(|(face, _)| *face).collect();
        // A face bounded by the walls' ends alone (the cap inside the outline's excursion) is
        // no wider than the allowance either.
        let ends_alone: Vec<bool> = (body.loops.iter())
            .map(|l| l.uses.iter().all(|(e, _)| cut.contains(e)))
            .collect();
        let cap: Vec<bool> = (body.faces.iter())
            .map(|f| {
                !gone.contains(&f.entity)
                    && !f.points
                    && !f.loops.is_empty()
                    && f.loops.iter().all(|&l| ends_alone.get(l) == Some(&true))
            })
            .collect();
        for (face, l) in walls {
            let Some(Some(h)) = read.get(&l) else {
                continue;
            };
            self.joins.merged.insert(h.gone, (h.kept, h.against));
            self.joins.dropped.insert(face);
            self.joins.notes.push(Note::HairpinDropped {
                face,
                kept: h.kept,
                gone: h.gone,
            });
        }
        for &k in body.listed.iter().filter(|&&k| cap.get(k) == Some(&true)) {
            let Some(f) = body.faces.get(k) else {
                continue;
            };
            self.joins.dropped.insert(f.entity);
            self.joins
                .notes
                .push(Note::HairpinCapDropped { face: f.entity });
        }
        self.joins.cut.extend(cut);
    }

    /// The loop of `es` as that of a wall to leave out: two open uses of two edges on one curve
    /// over one interval between the same two vertices, every other use a closed edge proved
    /// within `allowance` of its vertex, none of them made one with another or collapsed
    /// already. `None` keeps the faces it bounds as written.
    fn hairpin(
        &mut self,
        es: &[Use],
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Hairpin> {
        let (mut open, mut closed) = (Vec::new(), Vec::new());
        for &(e, _) in es {
            if self.joins.collapsed.contains(&e) || self.joins.merged.contains_key(&e) {
                return None;
            }
            let [a, z] = self.ends_of(e)?;
            if a == z {
                closed.push(e);
            } else {
                open.push(e);
            }
        }
        let [x, y] = open.as_slice() else {
            return None;
        };
        let (x, y) = (*x, *y);
        let ([a, b], [c, d]) = (self.ends_of(x)?, self.ends_of(y)?);
        if x == y || !((a == c && b == d) || (a == d && b == c)) {
            return None;
        }
        // The same curve over the same interval: the two sides coincide exactly, and nothing
        // is decided by how near two different curves come.
        let (cx, ix) = self.edge_span(x, budget, stop)?;
        let (cy, iy) = self.edge_span(y, budget, stop)?;
        if cx != cy || ix != iy {
            return None;
        }
        // A bounded curve that closes on itself (a spline circle) gives one interval for both
        // of its arcs between two points, so the same interval does not prove the same piece.
        if let ParamDomain::Bounded(whole) = cx.domain()
            && cx.point(whole.min()).distance(cx.point(whole.max())) <= allowance
        {
            return None;
        }
        for &e in &closed {
            if !self.closed_within(e, allowance, budget, stop) {
                return None;
            }
        }
        Some(Hairpin {
            kept: x,
            gone: y,
            against: a != c,
            ends: closed,
        })
    }

    /// Whether the closed `EDGE_CURVE` `edge` is proved within `allowance` of its vertex over
    /// all of its curve it can run: one period, or the whole of a bounded curve.
    fn closed_within(
        &mut self,
        edge: u64,
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> bool {
        let Some(([v, _], (curve, [s, _], _))) =
            self.file_ends(edge).zip(self.edge_feet(edge, budget, stop))
        else {
            return false;
        };
        let Some(at) = self.vertex_at(self.joins.find(v)) else {
            return false;
        };
        let (lo, hi) = match curve.domain() {
            ParamDomain::Periodic { period, .. } => (s, s + period),
            ParamDomain::Bounded(whole) => (whole.min(), whole.max()),
            _ => return false,
        };
        !matches!(curve, Curve::Line(_)) && curve.stays_within(lo, hi, at, allowance)
    }
}
