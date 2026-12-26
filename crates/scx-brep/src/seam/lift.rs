// Written for solidcorex. Apache-2.0.
//! A seam whose end lies on a feature of its face's rim (#24728): the wall of a notch cut
//! into a frustum's top rim, whose seam ends on the dip the frustum's side cuts into that
//! wall, or the frustum's own seam on the same dip. The seam's end cannot slide there, and
//! every turn that keeps it on the dip leaves the dip split at a vertex whose offset may not
//! exist.
//!
//! On a cylinder or a cone the seam is a ruling, on a sphere a meridian from a pole (row
//! `PF39`: a notch cut down from a sphere's flat rim at its seam). Turned to an angle that
//! no feature covers, it meets its loop again on one arc of the rim (a circle about the
//! axis): that arc is split there, the seam ends at the new vertex, and the feature's edges
//! run on past the vertex the seam left.

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_surface::Surface;

use super::{FaceRead, Layout, Rims, Rotation, about_axis, carried, circle_about};
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin, Refusal};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord};

/// Whether `c` is a meridian of a surface of revolution about `frame`'s axis: its centre on
/// the axis and its plane through it, each within `reach`.
pub(super) fn meridian(c: &scx_curve::Circle, frame: &Frame, reach: f64) -> bool {
    let z = frame.z().as_vec();
    let w = c.frame().origin() - frame.origin();
    let off = (w - z * w.dot(z)).length();
    let tilt = c.frame().z().as_vec().dot(z).abs() * c.radius().mm();
    off <= reach && tilt <= reach
}

/// The parameter at which the seam `curve` over `interval`, run on past its ends, stands at
/// height `h` along `frame`'s axis: a ruling's by its linear height, a meridian's by the
/// root of `centre + A cos(t - phi) = h` on the half turn between the poles that holds the
/// seam (its height is monotone there). `None` for any other curve, or a height the
/// meridian does not reach.
pub(super) fn at_height(curve: &Curve, interval: Extent1d, frame: &Frame, h: f64) -> Option<f64> {
    let z = frame.z().as_vec();
    let (lo, hi) = (interval.min(), interval.max());
    let linear = || {
        let height = |t: f64| (curve.point(t) - frame.origin()).dot(z);
        let (h0, h1) = (height(lo), height(hi));
        lo + (hi - lo) * ((h - h0) / (h1 - h0))
    };
    let s = match curve {
        Curve::Line(_) => linear(),
        // Row `PF4669`: a ruling kept as the net's iso line, a segment at linear speed.
        Curve::Nurbs(n) if straight(n) => linear(),
        Curve::Circle(c) => {
            let r = c.radius().mm();
            let sign = match c.sense() {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let (ax, ay) = (
                c.frame().x().as_vec().dot(z) * r,
                sign * c.frame().y().as_vec().dot(z) * r,
            );
            let amp = fmath::hypot(ax, ay);
            let phi = fmath::atan2(ay, ax);
            let k = (h - (c.frame().origin() - frame.origin()).dot(z)) / amp;
            if !(k.abs() <= 1.0) {
                return None;
            }
            let a = fmath::acos(k);
            // the half turn between the poles that holds the seam: past `phi` (the top) on
            // one side or the other, its height monotone there; the root on that half, the
            // turn nearest the seam's middle
            let turn = core::f64::consts::TAU;
            let mid = 0.5 * (lo + hi);
            let off = (mid - phi + 0.5 * turn).rem_euclid(turn) - 0.5 * turn;
            let t = if off >= 0.0 { phi + a } else { phi - a };
            t + turn * ((mid - t) / turn).round()
        }
        _ => return None,
    };
    s.is_finite().then_some(s)
}

/// Whether `n` is a segment run at linear speed: of degree 1 on two points, with no weights
/// or equal ones (a ruling as a net's iso line, row `PF4669`), so its height along an axis
/// is linear in its parameter.
fn straight(n: &scx_nurbs::NurbsCurve<3>) -> bool {
    n.degree() == 1
        && n.points().len() == 2
        && n.weights()
            .is_none_or(|w| w.windows(2).all(|p| matches!(p, [a, b] if a == b)))
}

/// A seam to move off a feature.
pub(super) struct Lift {
    /// The layout without the end that leaves: the rims' arcs are in none of its lists, so
    /// the hull of its `rest` is the features alone.
    pub(super) lay: Layout,
    /// The vertex the seam leaves.
    pub(super) left: VertexId,
    /// The seam's id.
    id: EdgeId,
    /// The seam (an index of the read edges), and which of its ends leaves.
    seam: (usize, usize),
    /// The loop of the face that holds the seam.
    at: usize,
    /// The seam loop's arcs about the axis (indices of the read edges), those of the rim the
    /// kept end slides on left out.
    arcs: Vec<usize>,
}

/// Where the lifted end lands: the arc, its parameter there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Onto {
    pub(super) arc: EdgeId,
    pub(super) t: f64,
}

/// The seam of `lay` as one to move off a feature: a cylinder's or cone's one seam, a
/// ruling, or a sphere's, a meridian, of whose two ends exactly one is left out to make the layout one the turn can
/// carry. `None` for any other shape.
pub(super) fn off_feature<I>(
    rec: &FaceRecord,
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    face: FaceId,
    edges: impl Fn() -> I,
) -> Option<Lift>
where
    I: Iterator<Item = (EdgeId, [VertexId; 2], bool)>,
{
    let &[seam] = lay.seams.as_slice() else {
        return None;
    };
    let e = read.edges.get(seam)?;
    let EdgeShape::Curve { curve, .. } = &e.shape else {
        return None;
    };
    // a cylinder's or cone's ruling, or a sphere's meridian (row `PF39`); a ruling kept as
    // a net's straight iso line where a Boolean read the net as its cylinder or cone (row
    // `PF4669`)
    let shaped = match (&read.surface, curve) {
        (Surface::Cylinder(_) | Surface::Cone(_), Curve::Line(_)) => true,
        (Surface::Cylinder(_) | Surface::Cone(_), Curve::Nurbs(n)) => straight(n),
        (Surface::Sphere(_), Curve::Circle(c)) => meridian(c, frame, e.reach),
        _ => false,
    };
    if e.uses != 2 || !shaped {
        return None;
    }
    let mut holding = rec
        .loops
        .iter()
        .enumerate()
        .filter(|(_, l)| l.uses.iter().any(|u| u.edge == e.id));
    let (at, seam_loop) = holding.next()?;
    if holding.next().is_some() {
        return None;
    }
    let mut found = None;
    for (end, &left) in e.ends.iter().enumerate() {
        if !lay.moved.contains(&left) {
            continue;
        }
        let moved: Vec<VertexId> = lay.moved.iter().copied().filter(|&v| v != left).collect();
        let (mut rims, mut rest, mut arcs) = (Vec::new(), Vec::new(), Vec::<usize>::new());
        for (i, g) in read.edges.iter().enumerate() {
            if i == seam {
                continue;
            }
            if g.ends.iter().any(|v| moved.contains(v)) {
                rims.push(i);
            } else if g.uses == 1
                && g.ends[0] != g.ends[1]
                && matches!(&g.shape, EdgeShape::Curve { curve, .. }
                    if about_axis(curve, frame, g.reach))
                && seam_loop.uses.iter().any(|u| u.edge == g.id)
            {
                arcs.push(i);
            } else {
                rest.push(i);
            }
        }
        // An arc of the rim the kept end slides on is no place for the end that leaves: it is
        // one of the rim's other edges, which the hull holds, so that the gap lies over the
        // two arcs that meet at the kept end (row `PF6373`: a cap's circle in three arcs).
        let slides_on = |g: &super::FaceEdge| {
            let circle = |g: &super::FaceEdge| match &g.shape {
                EdgeShape::Curve { curve, .. } => circle_about(curve, frame, g.reach),
                EdgeShape::Collapsed => None,
            };
            circle(g).is_some_and(|(h, r)| {
                rims.iter().filter_map(|&i| read.edges.get(i)).any(|rim| {
                    let reach = g.reach.max(rim.reach);
                    circle(rim)
                        .is_some_and(|(hr, rr)| (h - hr).abs() <= reach && (r - rr).abs() <= reach)
                })
            })
        };
        let (beside, arcs): (Vec<usize>, Vec<usize>) = arcs
            .into_iter()
            .partition(|&i| read.edges.get(i).is_some_and(slides_on));
        rest.extend(beside);
        let lay = Layout {
            seams: vec![seam],
            rims,
            rest,
            moved,
        };
        // The seam's own use at the end that leaves is all the turn drops there.
        let others = edges().filter(|(id, ..)| *id != e.id);
        if arcs.is_empty()
            || edges().any(|(id, _, shared)| id == e.id && shared)
            || carried(read, frame, &lay, face, Rims::Broken, others).is_err()
        {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some(Lift {
            lay,
            left,
            id: e.id,
            seam: (seam, end),
            at,
            arcs,
        });
    }
    found
}

impl Lift {
    /// The seam, as an index of the read edges.
    pub(super) const fn seam_index(&self) -> usize {
        self.seam.0
    }

    /// The one arc the seam turned by `rot` ends on, and the face read with the seam grown
    /// (or shrunk) to it. No feature covers the new angle, so between its other end and the
    /// one arc that holds the angle the ruling (or meridian) lies inside the face. `None` where no arc or
    /// more than one holds the angle, or the seam would be no longer than its reach.
    pub(super) fn onto(
        &self,
        read: &FaceRead,
        frame: &Frame,
        rot: &Rotation,
    ) -> Option<(Onto, FaceRead)> {
        let (seam, end) = self.seam;
        let e = read.edges.get(seam)?;
        let EdgeShape::Curve { curve, interval } = &e.shape else {
            return None;
        };
        let z = frame.z().as_vec();
        let (lo, hi) = (interval.min(), interval.max());
        let mut found = None;
        for a in self.arcs.iter().filter_map(|&i| read.edges.get(i)) {
            if let EdgeShape::Curve {
                curve: arc @ Curve::Nurbs(_),
                interval: over,
            } = &a.shape
            {
                // Row `PF4669`: an arc kept as a NURBS curve on its circle about the axis.
                let (h, _) = circle_about(arc, frame, a.reach)?;
                let s = at_height(curve, *interval, frame, h)?;
                let p = rot.point(curve.point(s));
                let reach = a.reach.max(e.reach);
                let Some(t) = super::nurbs_at(arc, *over, p, reach) else {
                    continue;
                };
                if found.is_some() {
                    return None;
                }
                let grown = if end == 0 {
                    Extent1d::new(s, hi)
                } else {
                    Extent1d::new(lo, s)
                }?;
                if (curve.point(grown.max()) - curve.point(grown.min())).length() <= reach {
                    return None;
                }
                found = Some((Onto { arc: a.id, t }, grown));
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval: over,
            } = &a.shape
            else {
                return None;
            };
            // The seam's parameter at the arc's height, and the point there, turned.
            let h = (c.frame().origin() - frame.origin()).dot(z);
            let s = at_height(curve, *interval, frame, h)?;
            let p = rot.point(curve.point(s));
            let w = p - c.frame().origin();
            let (x, y) = (w.dot(c.frame().x().as_vec()), w.dot(c.frame().y().as_vec()));
            let reach = a.reach.max(e.reach);
            let slack = reach / c.radius().mm();
            let turn = core::f64::consts::TAU;
            let t = over.min() + (fmath::atan2(y, x) - over.min()).rem_euclid(turn);
            if t >= over.max() + slack && t <= over.min() + turn - slack {
                continue;
            }
            // At one of the arc's ends, or on a second arc: not a place for the end.
            if found.is_some()
                || t <= over.min() + slack
                || t >= over.max() - slack
                || (c.point(t) - p).length() > reach
            {
                return None;
            }
            let grown = if end == 0 {
                Extent1d::new(s, hi)
            } else {
                Extent1d::new(lo, s)
            }?;
            if (curve.point(grown.max()) - curve.point(grown.min())).length() <= reach {
                return None;
            }
            found = Some((Onto { arc: a.id, t }, grown));
        }
        let (onto, interval) = found?;
        let mut grown = read.clone();
        if let Some(g) = grown.edges.get_mut(seam) {
            g.shape = EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            };
        }
        Some((onto, grown))
    }

    /// Splits the arc, ends the seam at the new vertex, and takes the seam's side of its
    /// loop (the seam both ways and what lies past its other end) from the vertex it left to
    /// the new one ([`plan_move`]). The new vertex, and the seam's end that moved to it, as
    /// [`Lifted`] records them; `None` where it could not, and the caller puts the draft back.
    pub(super) fn carry(&self, draft: &mut Draft, face: FaceId, onto: Onto) -> Option<Lifted> {
        carry_onto(
            draft,
            face,
            Ends {
                seam: self.id,
                end: self.seam.1,
                left: self.left,
                at: self.at,
            },
            onto,
        )
    }
}

/// The seam end a lift moves: the seam, which of its ends, the vertex on the feature that
/// end leaves, and the loop of the face that holds the seam.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ends {
    pub(super) seam: EdgeId,
    pub(super) end: usize,
    pub(super) left: VertexId,
    pub(super) at: usize,
}

/// [`Lift::carry`] of `ends` onto the arc and parameter of `onto`, for a seam read by any
/// surface's layout (a closed B-spline's too, [`super::spline`]).
pub(super) fn carry_onto(
    draft: &mut Draft,
    face: FaceId,
    ends: Ends,
    onto: Onto,
) -> Option<Lifted> {
    let (w, piece) = draft.split_edge(onto.arc, onto.t).ok()?;
    let lifted = Lifted {
        seam: ends.seam,
        end: ends.end,
        left: ends.left,
        landed: w,
        at: ends.at,
        split: [onto.arc, piece],
    };
    let relink = plan_move(draft, face, &lifted, ends.left, w)?;
    relink.apply(draft, face);
    Some(lifted)
}

/// A seam end [`Lift::carry`] moved off a feature: what the turn back needs to carry it
/// back ([`plan_back`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Lifted {
    /// The seam.
    seam: EdgeId,
    /// Which of its ends moved.
    end: usize,
    /// The vertex on the feature it left.
    left: VertexId,
    /// The vertex it landed on, splitting the rim's arc.
    landed: VertexId,
    /// The loop of the face that holds the seam.
    at: usize,
    /// The rim's arc split at `landed`, and the new edge past it.
    split: [EdgeId; 2],
}

impl Lifted {
    /// The rim's arc the seam's end split, and the new edge from the landed vertex on to
    /// the arc's old end.
    pub(super) const fn split(&self) -> [EdgeId; 2] {
        self.split
    }

    /// The seam.
    pub(super) const fn seam(&self) -> EdgeId {
        self.seam
    }

    /// The vertex on the feature the seam's end left.
    pub(super) const fn left(&self) -> VertexId {
        self.left
    }
}

/// The loop of a lifted seam's face rewritten to carry the seam's end from one vertex to
/// another ([`plan_move`]): the loop's uses, and the seam's end that moves.
pub(super) struct Relink {
    at: usize,
    uses: Vec<EdgeUse>,
    seam: EdgeId,
    end: usize,
    to: VertexId,
}

impl Relink {
    /// Writes the loop and the seam's end.
    fn apply(self, draft: &mut Draft, face: FaceId) {
        let Self {
            at,
            uses,
            seam,
            end,
            to,
        } = self;
        draft.edit_face(face, |r| {
            if let Some(l) = r.loops.get_mut(at) {
                l.uses = uses;
            }
        });
        if let Some(g) = draft.edge_mut(seam)
            && let Some(v) = g.ends.get_mut(end)
        {
            *v = to;
        }
    }
}

/// How to take the seam's side of its loop (the seam both ways and what lies past its other
/// end) from `from`, where the seam's end `lifted.end` lies, to the one use of the rest of
/// the loop that ends at `to`, ending the seam at `to`. Read from the draft alone; `None`
/// where the loop does not leave `from` along the seam and come back to it, or no single
/// use of the rest ends at `to`.
fn plan_move(
    draft: &Draft,
    face: FaceId,
    lifted: &Lifted,
    from: VertexId,
    to: VertexId,
) -> Option<Relink> {
    plan_move_of(
        draft,
        face,
        Ends {
            seam: lifted.seam,
            end: lifted.end,
            left: from,
            at: lifted.at,
        },
        to,
    )
}

/// Ends the seam of `ends` at `to` instead of `ends.left`, its loop relinked as
/// [`plan_move`] plans it (a seam turned through a vertex of its face, `super::through`).
/// `None`, the draft unchanged, where the loop does not allow it.
pub(super) fn move_end(draft: &mut Draft, face: FaceId, ends: Ends, to: VertexId) -> Option<()> {
    let relink = plan_move_of(draft, face, ends, to)?;
    relink.apply(draft, face);
    Some(())
}

/// [`plan_move`] of the seam end `ends` (its seam, end, loop and the vertex `ends.left` it
/// leaves) to `to`.
fn plan_move_of(draft: &Draft, face: FaceId, ends: Ends, to: VertexId) -> Option<Relink> {
    let Ends {
        seam,
        end,
        left: from,
        at,
    } = ends;
    let mut uses = draft
        .face(face)
        .and_then(|f| f.record().loops.get(at).map(|l| l.uses.clone()))?;
    // Start the loop where the walk leaves `from` along the seam.
    let walk = |u: &EdgeUse| {
        let [a, b] = draft.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let leaves = |u: &EdgeUse, v: VertexId| walk(u).is_some_and(|[a, _]| a == v);
    let reaches = |u: &EdgeUse, v: VertexId| walk(u).is_some_and(|[_, b]| b == v);
    let out = uses
        .iter()
        .position(|u| u.edge == seam && leaves(u, from))?;
    uses.rotate_left(out);
    let home = uses
        .iter()
        .skip(1)
        .position(|u| u.edge == seam && reaches(u, from))?;
    let mut side: Vec<EdgeUse> = uses.drain(..home + 2).collect();
    let mut cuts = uses
        .iter()
        .enumerate()
        .filter(|(_, u)| reaches(u, to))
        .map(|(i, _)| i);
    let (Some(cut), None) = (cuts.next(), cuts.next()) else {
        return None;
    };
    let tail = uses.split_off(cut + 1);
    uses.append(&mut side);
    uses.extend(tail);
    draft.edge(seam)?.ends().get(end)?;
    Some(Relink {
        at,
        uses,
        seam,
        end,
        to,
    })
}

/// Why a lifted seam end cannot be carried back ([`plan_back`]): the face no longer holds
/// the layout the lift left.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LiftGone {
    /// The seam no longer ends at the vertex it landed on.
    SeamMoved,
    /// The vertex the seam's end left is gone.
    LeftGone,
    /// Edges other than the seam and the arc's two pieces end at the landed vertex.
    LandedShared,
    /// The seam's loop no longer runs along the seam both ways and on past the vertex it
    /// left.
    LoopChanged,
}

/// How to carry the seam end [`Lift::carry`] moved back to the vertex it left: the pin's
/// `seams_back` turns the seam back to its input ruling and joins the edges at the turned
/// seam's ends (`seam_turn::join_at`). Read from the draft alone, before anything is
/// written; [`LiftGone`] where the face no longer holds the lifted layout.
pub(super) fn plan_back(draft: &Draft, face: FaceId, lifted: &Lifted) -> Result<Back, LiftGone> {
    let seam = draft.edge(lifted.seam).ok_or(LiftGone::SeamMoved)?;
    if seam.ends().get(lifted.end) != Some(&lifted.landed) {
        return Err(LiftGone::SeamMoved);
    }
    if draft.vertex(lifted.left).is_none() {
        return Err(LiftGone::LeftGone);
    }
    let at: Vec<EdgeId> = draft
        .edges()
        .filter(|e| e.ends().contains(&lifted.landed))
        .map(crate::view::Edge::id)
        .collect();
    if at.len() != 3 || !at.contains(&lifted.seam) {
        return Err(LiftGone::LandedShared);
    }
    let relink =
        plan_move(draft, face, lifted, lifted.landed, lifted.left).ok_or(LiftGone::LoopChanged)?;
    Ok(Back {
        relink,
        landed: lifted.landed,
    })
}

/// A lifted seam end to carry back ([`plan_back`]).
pub(super) struct Back {
    relink: Relink,
    landed: VertexId,
}

impl Back {
    /// Carries the seam's end back to the vertex it left: its loop and end written.
    pub(super) fn carry(self, draft: &mut Draft, face: FaceId) -> Joint {
        self.relink.apply(draft, face);
        Joint {
            landed: self.landed,
        }
    }
}

/// Where the rim's arc is joined again once the seam's end is carried back.
pub(super) struct Joint {
    landed: VertexId,
}

impl Joint {
    /// Joins the rim's arc at the vertex the seam end landed on, writing the pcurves of its
    /// faces again exactly (`Draft::join_edges_at_anew`; the draft is unchanged on its
    /// refusal).
    pub(super) fn join(self, draft: &mut Draft, doc: Document) -> Result<EdgeJoin, Refusal> {
        draft.join_edges_at_anew(self.landed, &doc)
    }

    /// [`Joint::join`] where the arc's two pieces are one pcurve running on in every face
    /// (a closed B-spline's rim, restored to its pieces), whose other pcurves the exact
    /// writer may not write: joined as they are (`Draft::join_edges_at`).
    pub(super) fn join_running_on(
        self,
        draft: &mut Draft,
        doc: Document,
    ) -> Result<EdgeJoin, Refusal> {
        draft.join_edges_at(self.landed, &std::collections::BTreeSet::new(), &doc)
    }
}
