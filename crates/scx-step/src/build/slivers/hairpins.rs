// Written for solidcorex. Apache-2.0.
//! Walls no wider than the file's allowance left out (the pin's `Assembly::drop_hairpin_faces`,
//! solidcore#3292, T-24).
//!
//! Some writers leave a wall where an outline runs out and back along itself: a face of one
//! loop whose two open edges are the same curve over the same interval between the same two
//! vertices (its two sides one line, another loop along one of them at least), its other edges
//! closed on their vertex with curves that stay within the allowance of it (the wall's ends).
//! Kept, the face runs along one line both ways and the shell cannot be oriented. It is left out: its closed edges drop out of every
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
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use super::{FileFace, FileFaces, Reading, Use};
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
        let old = self.body.source.is_as_in_0_8();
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
                .or_insert_with(|| self.hairpin(body, l, &lp.uses, allowance, budget, stop));
            let Some(wall) = wall else {
                continue;
            };
            // Without closed edges at its ends nothing tells a wall from the rest of a surface
            // that closes on itself: a ball bounded by its seam, written as two edges, another
            // face standing on one of them. The other edge is then the ball's alone.
            let lone = |e: u64| body.loops_of(e).all(|m| m == l);
            // 0.8.0 asked neither this nor, in [`Self::hairpin`], the like.
            if !old
                && wall.ends.is_empty()
                && (lone(wall.kept) || lone(wall.gone))
                && self.may_close(face, budget, stop)
            {
                self.asm.read_since_0_8();
                continue;
            }
            walls.push((face.entity, l));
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

    /// The loop `own` of `body`, its uses `es`, as that of a wall to leave out: two open uses of
    /// two edges on one curve over one interval between the same two vertices, one of them at
    /// least used by another loop too, every other use a closed edge proved within `allowance`
    /// of its vertex, none of them made one with another or collapsed already. `None` keeps the
    /// faces it bounds as written.
    fn hairpin(
        &mut self,
        body: &FileFaces,
        own: usize,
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
        // is decided by how near two different curves come. That holds for a spline that closes
        // on itself too: an arc that runs over its joint has no interval ([`Self::edge_feet`]),
        // so the two arcs between two points never give the same one.
        let mut span = |e: u64| {
            let (curve, [s, t], _) = self.edge_feet(e, budget, stop)?;
            Some((curve, Extent1d::new(s.min(t), s.max(t))?, s > t))
        };
        let (cx, ix, back_x) = span(x)?;
        let (cy, iy, back_y) = span(y)?;
        if cx != cy || ix != iy {
            return None;
        }
        // On a curve that closes only by more than the allowance, an edge written from its end to
        // its start against its own sense may be the line over that gap: the face between it and
        // the rest is then the whole disk, and no wall. It is not taken for one where the curve
        // is not proved at most twice as long as its two ends are apart, and no closed edges
        // say that this is a wall.
        let old = self.body.source.is_as_in_0_8();
        if !old && closed.is_empty() && back_x != back_y && !about_straight(&cx, ix) {
            self.asm.read_since_0_8();
            return None;
        }
        // A wall stands on another loop: on one side at least, as on the free border of a
        // sheet, or on one loop with both, as on a seam. A ball bounded by its seam alone, the
        // seam written as two edges, has two open uses on one arc as well.
        if !old && [x, y].iter().all(|&e| body.loops_of(e).all(|m| m == own)) {
            self.asm.read_since_0_8();
            return None;
        }
        // 0.8.0 left none out along a bounded curve that closes on itself.
        let closes = matches!(cx.domain(), ParamDomain::Bounded(whole)
            if cx.point(whole.min()).distance(cx.point(whole.max())) <= allowance);
        if closes && old {
            return None;
        }
        for &e in &closed {
            if !self.closed_within(e, allowance, budget, stop) {
                return None;
            }
        }
        if closes {
            self.asm.read_since_0_8();
        }
        Some(Hairpin {
            kept: x,
            gone: y,
            against: a != c,
            ends: closed,
        })
    }

    /// Whether the surface of `face` may close on itself all round, as a ball does: no plane,
    /// cylinder, cone or extrusion, and no spline whose first and last rows of points are apart
    /// both ways. One that cannot be read here may.
    fn may_close(&mut self, face: &FileFace, budget: &mut Budget, stop: &Stop) -> bool {
        use scx_p21::part42::geom::Surface;
        let Some(read) = self.surface(face.surface, budget, stop) else {
            return true;
        };
        let near = self.asm.allowance();
        let meet = |p: Option<&[f64; 3]>, q: Option<&[f64; 3]>| {
            let at = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
            p.zip(q)
                .is_none_or(|(p, q)| (at(p) - at(q)).length() <= near)
        };
        match crate::geom::untrimmed(&read).0 {
            Surface::Plane { .. }
            | Surface::Cylinder { .. }
            | Surface::Cone { .. }
            | Surface::Extrusion { .. } => false,
            Surface::BSpline(b) => {
                let rim = b.points.len() + b.points.first().map_or(0, Vec::len);
                if stop.check().is_err() || budget.charge(rim as u64).is_err() {
                    return true;
                }
                let ends = b.points.first().zip(b.points.last());
                ends.is_none_or(|(a, z)| a.iter().zip(z).all(|(p, q)| meet(Some(p), Some(q))))
                    || b.points.iter().all(|row| meet(row.first(), row.last()))
            }
            _ => true,
        }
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

/// Whether `curve` over `piece` is proved at most twice as long as its two ends are apart.
fn about_straight(curve: &Curve, piece: Extent1d) -> bool {
    let apart = (curve.point(piece.max()) - curve.point(piece.min())).length();
    let short = curve.length_at_most(piece, 2.0 * apart, LENGTH_PIECES);
    matches!(short, Ok(Some(true)))
}

/// The most pieces a side is cut into to settle its length.
const LENGTH_PIECES: usize = 64;
