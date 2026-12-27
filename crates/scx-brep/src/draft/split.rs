// Written for solidcorex. Apache-2.0.
//! An edge cut in two at a parameter of its curve: [`Draft::split_edge`].
//!
//! The edge keeps its id, its curve and its start, and now ends at a new vertex on the curve
//! at `t`; a new edge on the same curve runs from that vertex to the old end. Each face's use
//! of the edge becomes two uses in a row, in the loop's direction: the old edge's piece and
//! the new one's, each over its own part of the interval, with the same pcurve (a pcurve runs
//! over the edge's own interval, so a piece of it is the pcurve over the piece). The new
//! edge's fins are the old one's, in their radial order, and it keeps the old edge's
//! recorded accuracy. A wire edge (no fins) is in its shell's list, and the new edge follows it
//! there. The point set of the body is the same; only the edge's run is cut.
//!
//! The new vertex and edge are recorded as pieces of the old edge ([`Origin::Edge`]).
//!
//! The inverse of [`Draft::join_edges_at`] where the edge's curve is the one both pieces lie
//! on.
//!
//! [`Draft::split_edge_into`] cuts an edge into pieces that each hold their own curve: the
//! edge's curve and each use's pcurve cut to the piece and moved onto the piece's own
//! parameter where it has one (row PF4052: a rib's tight end written as a piece whose curve
//! check tolerance scales with its own box).

use core::fmt;

use std::sync::Arc;

use scx_curve::{Curve, Curve2, ParamShift, shifted_nurbs};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;

use super::Draft;
use crate::changes::Origin;
use crate::error::{Absent, TableFull};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeGeom, EdgeShape, UseGeom, VertexRecord};

/// Why [`Draft::split_edge`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SplitError {
    /// The draft holds no such edge.
    Absent(Absent),
    /// The edge has no curve (collapsed, or its curve not yet attached).
    NoCurve {
        /// The edge.
        edge: EdgeId,
    },
    /// The parameter is not strictly inside the edge's interval.
    NotInside {
        /// The edge.
        edge: EdgeId,
        /// The parameter asked.
        t: f64,
    },
    /// A piece's curve or a use's pcurve could not be cut to the piece or moved onto its
    /// parameter ([`Draft::split_edge_into`]).
    Piece {
        /// The edge.
        edge: EdgeId,
    },
    /// A table has no id left.
    Full(TableFull),
}

impl SplitError {
    /// The kind: [`ErrorKind::Refused`] for an absent edge, one with no curve or a parameter
    /// not inside it, [`ErrorKind::Exhausted`] for a full table.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Absent(_)
            | Self::NoCurve { .. }
            | Self::NotInside { .. }
            | Self::Piece { .. } => ErrorKind::Refused,
            Self::Full(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Absent(_) => "split_edge_absent",
            Self::NoCurve { .. } => "split_edge_no_curve",
            Self::NotInside { .. } => "split_edge_not_inside",
            Self::Piece { .. } => "split_edge_piece",
            Self::Full(e) => e.name(),
        }
    }
}

impl fmt::Display for SplitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent(e) => write!(f, "split edge: {e}"),
            Self::NoCurve { edge } => write!(f, "split edge: edge {edge} has no curve"),
            Self::NotInside { edge, t } => {
                write!(f, "split edge: {t} is not inside edge {edge}'s interval")
            }
            Self::Piece { edge } => {
                write!(f, "split edge: a piece of edge {edge} could not be written")
            }
            Self::Full(e) => write!(f, "split edge: {e}"),
        }
    }
}

impl core::error::Error for SplitError {}

impl Draft {
    /// Cuts `edge` in two at its curve's parameter `t` (module docs): `edge` runs from its
    /// start to a new vertex at `t`, and the returned new edge from there to its old end.
    ///
    /// # Errors
    ///
    /// [`SplitError`], leaving the draft unchanged.
    pub fn split_edge(&mut self, edge: EdgeId, t: f64) -> Result<(VertexId, EdgeId), SplitError> {
        let g = self.t.edges.get(edge).ok_or_else(|| {
            SplitError::Absent(Absent {
                entity: edge.into(),
            })
        })?;
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return Err(SplitError::NoCurve { edge });
        };
        if self.pending.contains(&edge) {
            return Err(SplitError::NoCurve { edge });
        }
        let (Some(first), Some(second)) = (
            Extent1d::new(interval.min(), t),
            Extent1d::new(t, interval.max()),
        ) else {
            return Err(SplitError::NotInside { edge, t });
        };
        if !(t > interval.min() && t < interval.max()) {
            return Err(SplitError::NotInside { edge, t });
        }
        self.room_for_cuts(1)?;
        let curve = curve.clone();
        let point = curve.point(t);
        let [start, end] = g.ends;
        let accuracy = g.accuracy.clone();
        let fins = self
            .t
            .adjacency
            .get(edge)
            .map_or_else(Default::default, |a| a.fins.clone());
        let mut faces: Vec<_> = fins.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();

        let mut vertex = VertexRecord::new(point);
        vertex.accuracy.clone_from(&accuracy);
        let v = self.add_vertex(vertex).map_err(SplitError::Full)?;
        let mut piece = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: second,
            },
            [v, end],
        );
        piece.accuracy.clone_from(&accuracy);
        let new = self.add_edge(piece).map_err(SplitError::Full)?;
        if let Some(geom) = self.edge_mut(edge) {
            geom.shape = EdgeShape::Curve {
                curve,
                interval: first,
            };
            geom.ends = [start, v];
        }
        for face in faces {
            // perf: every use keeps its fin and adds one on the new edge,
            // whose radial order is copied below. No other fin changes.
            let Some((f, cells)) = self.take_face_cells(face) else {
                continue;
            };
            let mut kept = cells.before_split(f);
            for (j, l) in f.loops.iter_mut().enumerate() {
                // perf: only the loops that use the split edge grow. Work
                // backwards so inserting one piece never moves a use still
                // to visit, including the second use of a seam.
                for i in (0..l.uses.len()).rev() {
                    let Some(u) = l.uses.get_mut(i) else {
                        continue;
                    };
                    if u.edge != edge {
                        continue;
                    }
                    kept.forget_loop(j);
                    let mut next = u.clone();
                    next.edge = new;
                    if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                        *interval = first;
                    }
                    if let UseGeom::Pcurve { interval, .. } = &mut next.geom {
                        *interval = second;
                    }
                    let at = if u.sense == Sense::Forward { i + 1 } else { i };
                    l.uses.insert(at, next);
                }
            }
            f.cells = kept;
        }
        // the new edge's fins in the old one's radial order; an edge with none may be a shell's
        // wire (`finish` allows no wire with fins), and its new piece comes after it there
        // perf: every shell's wires are read once a cut, as a loop's uses are above.
        if fins.is_empty() {
            let shells: Vec<_> = self
                .t
                .shells
                .iter()
                .filter_map(|(id, s)| s.wires.iter().position(|&e| e == edge).map(|pos| (id, pos)))
                .collect();
            for (shell, pos) in shells {
                if let Some(rec) = self.shell_mut(shell) {
                    rec.wires.insert(pos + 1, new);
                }
            }
        } else if let Some(adj) = self.adjacency_mut(new) {
            adj.fins = fins;
        }
        // both pieces of `edge`; the draft holds them, so neither refuses
        self.derive(v, Origin::Edge(edge)).ok();
        self.derive(new, Origin::Edge(edge)).ok();
        Ok((v, new))
    }

    /// Whether the tables hold `cuts` more vertices and edges: asked before the first write, so
    /// a full table leaves the draft as it was.
    fn room_for_cuts(&self, cuts: usize) -> Result<(), SplitError> {
        self.t.vertices.room(cuts).map_err(SplitError::Full)?;
        self.t.edges.room(cuts).map_err(SplitError::Full)
    }

    /// Cuts `edge` into `pieces` (module docs): each a part of the edge's interval, in order,
    /// meeting end to end and covering it, with the change of parameter its piece is written
    /// on. The edge keeps the first piece; the new edges, in order, hold the others. Each
    /// piece's curve is the edge's cut to the piece ([`Curve::restrict`]) and each use's
    /// pcurve likewise, both moved by the piece's shift (a NURBS curve's knots moved,
    /// [`shifted_nurbs`]; the pcurve's [`Curve2::reparametrized`]), so each piece lies on the
    /// same points with the same pcurves at the same places. Returns every piece's edge, the
    /// first `edge`.
    ///
    /// # Errors
    ///
    /// [`SplitError`], leaving the draft unchanged: [`SplitError::NotInside`] where a piece is
    /// empty (at its parameter) or the pieces do not cover the interval end to end (at its
    /// start), [`SplitError::NoCurve`] for an edge whose curve is still to come, one piece or
    /// more, [`SplitError::Full`] where the pieces need more ids than are left,
    /// [`SplitError::Piece`] where a curve or pcurve
    /// is not cut or moved.
    pub fn split_edge_into(
        &mut self,
        edge: EdgeId,
        pieces: &[(Extent1d, ParamShift)],
    ) -> Result<Vec<EdgeId>, SplitError> {
        let g = self.t.edges.get(edge).ok_or_else(|| {
            SplitError::Absent(Absent {
                entity: edge.into(),
            })
        })?;
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return Err(SplitError::NoCurve { edge });
        };
        if self.pending.contains(&edge) {
            return Err(SplitError::NoCurve { edge });
        }
        let (curve, interval) = (curve.clone(), *interval);
        let non_empty = pieces.iter().all(|(over, _)| over.min() < over.max());
        let ends_meet = pieces.windows(2).all(|w| match w {
            [a, b] => a.0.max() == b.0.min(),
            _ => true,
        });
        let covers = pieces.first().is_some_and(|p| p.0.min() == interval.min())
            && pieces.last().is_some_and(|p| p.0.max() == interval.max());
        if !(non_empty && ends_meet && covers) {
            let t = pieces
                .iter()
                .find(|(over, _)| over.min() >= over.max())
                .map_or_else(|| interval.min(), |(over, _)| over.min());
            return Err(SplitError::NotInside { edge, t });
        }
        let piece_err = SplitError::Piece { edge };
        // every piece's curve and every use's pcurve, before the draft is touched
        let mut uses: Vec<(FaceId, Sense, Curve2)> = Vec::new();
        if let Some(e) = self.edge(edge) {
            for u in e.uses().flatten() {
                if let UseGeom::Pcurve { curve, .. } = u.geom() {
                    uses.push((u.face().id(), u.sense(), curve.clone()));
                }
            }
        }
        let mut made = Vec::with_capacity(pieces.len());
        for &(over, shift) in pieces {
            let cut = curve.restrict(over).map_err(|_| piece_err.clone())?;
            let cut = if shift == ParamShift::NONE {
                cut
            } else {
                match cut {
                    Curve::Nurbs(n) => Curve::Nurbs(Arc::new(
                        shifted_nurbs(&n, shift).ok_or_else(|| piece_err.clone())?,
                    )),
                    _ => return Err(piece_err),
                }
            };
            let on = shift.extent(over).ok_or_else(|| piece_err.clone())?;
            let mut pcurves = Vec::with_capacity(uses.len());
            for (face, sense, pc) in &uses {
                let p = pc.restrict(over).map_err(|_| piece_err.clone())?;
                let p = if shift == ParamShift::NONE {
                    p
                } else {
                    p.reparametrized(shift).ok_or_else(|| piece_err.clone())?
                };
                pcurves.push((*face, *sense, p));
            }
            made.push((cut, on, pcurves));
        }
        // every cut is strictly inside and has its ids, so none of them refuses
        self.room_for_cuts(pieces.len().saturating_sub(1))?;
        // cut from the last piece down, so the edge keeps the first and each cut is inside
        let mut ids = vec![edge];
        for &(over, _) in pieces.iter().skip(1).rev() {
            let (_, new) = self.split_edge(edge, over.min())?;
            ids.insert(1, new);
        }
        for (&id, (cut, on, pcurves)) in ids.iter().zip(made) {
            if let Some(geom) = self.edge_mut(id) {
                geom.shape = EdgeShape::Curve {
                    curve: cut,
                    interval: on,
                };
            }
            for (face, sense, p) in pcurves {
                self.edit_face(face, |f| {
                    for l in &mut f.loops {
                        for u in &mut l.uses {
                            if u.edge == id && u.sense == sense {
                                u.geom = UseGeom::Pcurve {
                                    curve: p.clone(),
                                    interval: on,
                                };
                            }
                        }
                    }
                });
            }
        }
        Ok(ids)
    }
}

impl crate::Located for SplitError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::NoCurve { edge } | Self::NotInside { edge, .. } | Self::Piece { edge } => {
                edge.loci()
            }
            Self::Full(..) => Vec::new(),
        }
    }
}
