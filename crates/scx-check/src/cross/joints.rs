// Written for solidcorex. Apache-2.0.
//! The edges the two faces of a pair share, and how the faces leave each (module doc of
//! [`cross`](super), "The contact classifier first").

use std::sync::Arc;

use scx_brep::{Edge, EdgeId, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_ssi::analytic::Intersection;
use scx_surface::Closed;

use super::meeting::{Ended, Meeting};
use super::{Halt, analytic, flank, one_surface_overlap, over_faces, side};
use crate::findings::{Undecided, Why};
use crate::gaps::Found;
use crate::{Fold, fold};

/// The edges a pair shares, by how its faces leave them.
pub(super) struct Joints {
    /// One list for the pair and the proof asked last, which reads it after the pair has returned.
    pub(super) shared: Arc<Vec<EdgeId>>,
    /// Whether the faces leave a shared edge apart.
    pub(super) apart: bool,
    /// A shared edge the faces part from slowly (module doc, rim strips).
    pub(super) slow: bool,
    /// The shared edges the faces part from slowly.
    pub(super) slow_edges: Vec<EdgeId>,
    /// The first shared edge whose fold ties (module doc, "Tied folds on one surface").
    pub(super) tied: Option<EdgeId>,
    /// Whether a shared edge is a smooth joint (module doc, "Flat faces as their planes").
    pub(super) smooth_joint: bool,
    /// The shared edges the faces leave as a crease (module doc, "Corners decided first", a
    /// crease's unbanded end).
    pub(super) creases: Vec<EdgeId>,
}

impl Joints {
    /// Those of the pair `meeting`.
    pub(super) fn of(
        meeting: &Meeting<'_>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let &Meeting {
            body,
            a,
            b,
            ia,
            ib,
            ea,
            eb,
            zone,
            ..
        } = meeting;
        let [ba, bb] = &meeting.bounds;
        // The contact classifier on each edge the pair shares.
        let shared: Vec<EdgeId> = ba
            .iter()
            .filter(|x| bb.iter().any(|y| y.edge == x.edge))
            .map(|x| x.edge)
            .collect();
        let mut apart = false;
        let mut slow = false;
        let mut slow_edges: Vec<EdgeId> = Vec::new();
        let mut tied: Option<EdgeId> = None;
        let mut smooth_joint = false;
        let mut creases: Vec<EdgeId> = Vec::new();
        for &e in &shared {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            // An edge of more fins (a sheet standing on a solid's edge) is read on the pair's two
            // fins (row PF1963); where those do not part (a fold whose bends tie, or a leaving
            // not read) it is left to the search as before, not taken as tangent.
            let manifold = edge.fins().len() == 2;
            let read = fold(edge, [ia, ib], zone);
            if !manifold && matches!(read, Some(Fold::Tied) | None) {
                continue;
            }
            match read {
                Some(Fold::Apart { smooth }) => {
                    apart = true;
                    smooth_joint |= smooth;
                    if smooth {
                        slow = true;
                        slow_edges.push(e);
                    } else {
                        creases.push(e);
                    }
                }
                Some(Fold::Parted) => {
                    slow = true;
                    slow_edges.push(e);
                }
                // Bends that tie part at a higher order where the net shows it (module doc, "A slow
                // parting at higher order").
                Some(Fold::Tied) if side::leaves_slowly([a, b], [ea, eb], edge, zone) => {
                    slow = true;
                    slow_edges.push(e);
                }
                Some(Fold::Tied) | None => {
                    if ![a, b].iter().any(|f| flank::is_meridian(f.surface(), zone)) {
                        tied = tied.or(Some(e));
                        continue;
                    }
                    let transverse = match transverse(edge, budget, stop) {
                        Ok(t) => t,
                        Err(h) => return meeting.halt(h, out),
                    };
                    if transverse {
                        // Keep the conservative slow-edge search. Transversality does
                        // not say which way the trims leave or exclude another crossing.
                        slow = true;
                        slow_edges.push(e);
                    } else {
                        tied = tied.or(Some(e));
                    }
                }
            }
        }
        Ok(Self {
            shared: Arc::new(shared),
            apart,
            slow,
            slow_edges,
            tied,
            smooth_joint,
            creases,
        })
    }

    /// The pair's own closed form where a fold ties and it proves the faces one surface.
    ///
    /// A tied fold is decided only where the closed forms, or their numbers, prove the faces one
    /// surface, with width, at the pair's reach (module doc, "Tied folds on one surface"): then
    /// nothing lies on either side of the other near the edge, and the coincident rule reads the pair.
    /// That closed form is the pair's own, kept for the asking after.
    pub(super) fn one_surface(
        &self,
        meeting: &Meeting<'_>,
        budget: &mut Budget,
        out: &mut Found,
    ) -> Result<Option<Intersection>, Ended> {
        let &Meeting {
            a,
            b,
            ia,
            ib,
            accs,
            res,
            allowed,
            ea,
            eb,
            ..
        } = meeting;
        let Some(e) = self.tied else {
            return Ok(None);
        };
        let one = if analytic(a.surface()) && analytic(b.surface()) {
            if budget.charge(1).is_err() {
                out.undecided.push(meeting.open(Why::Exhausted));
                return Err(Ended::Answered);
            }
            let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
            match over_faces(a.surface(), &ea, b.surface(), &eb, reach, res) {
                Closed::Solved(Intersection::Coincident(pieces))
                    if pieces.iter().any(|o| o.has_width(a.surface(), allowed)) =>
                {
                    Some(Intersection::Coincident(pieces))
                }
                _ => None,
            }
        } else if a.surface() == b.surface() {
            // One spline or procedural surface, as below: its two faces lie on each other here.
            let pieces = one_surface_overlap(a.surface().domain(), ea, eb);
            pieces
                .iter()
                .any(|o| o.has_width(a.surface(), allowed))
                .then_some(Intersection::Coincident(pieces))
        } else {
            None
        };
        let Some(one) = one else {
            out.undecided.push(Undecided::FacesTangent {
                a: ia,
                b: ib,
                edge: e,
            });
            return Err(Ended::Answered);
        };
        Ok(Some(one))
    }
}

/// Whether the surfaces of the two uses of `edge` are shown not to touch along it
/// ([`flank::transverse_screw_edge`]).
fn transverse(edge: Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<bool, Halt> {
    let mut uses = edge.uses().map(|u| match u.geom() {
        UseGeom::Pcurve { curve, interval } => Some((curve, *interval, u.face().surface())),
        UseGeom::Point(_) => None,
    });
    match (uses.next(), uses.next(), uses.next()) {
        (Some(Some(x)), Some(Some(y)), None) => flank::transverse_screw_edge([x, y], budget, stop),
        _ => Ok(false),
    }
}
