// Written for solidcorex. Apache-2.0.
//! The strips along each face's sides, taken out of its box before it is asked (module doc of
//! [`cross`](crate::cross), "Rim strips").

use scx_brep::{EdgeId, Face, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_surface::Surface;

use crate::cross::joints::Joints;
use crate::cross::meeting::{Ended, Kept, Meeting};
use crate::cross::trace::nets::Nets;
use crate::cross::{band, box_key, inner, narrow, parted, rims_touch, ruling};
use crate::gaps::Found;

/// Each face's box less its strips, and what the bands and the asks read of how they were cut.
pub(in crate::cross) struct Strips {
    /// Each face's narrow ends.
    pub(in crate::cross) ends: [Vec<Extent2d>; 2],
    /// Each face's speeds over its whole box.
    pub(in crate::cross) face_speeds: [Option<band::AxisSpeeds>; 2],
    /// The vertices the faces share where they share no edge.
    pub(in crate::cross) at_corners: Vec<VertexId>,
    /// Each face's box less its strips and narrow ends.
    pub(in crate::cross) boxes: [Extent2d; 2],
}

impl Strips {
    /// Those of the pair `meeting`, which ends here where nothing is left of a face's box, or what is
    /// left of the two is proved apart.
    pub(in crate::cross) fn of(
        meeting: &Meeting<'_>,
        joints: &Joints,
        check_contact: bool,
        nets: &Nets<'_>,
        kept: &mut Kept<'_, '_>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let &Meeting {
            body,
            a,
            b,
            size,
            allowed,
            ea,
            eb,
            ..
        } = meeting;
        let &Joints {
            ref shared, slow, ..
        } = joints;
        let &Nets {
            surfaces: ref nets,
            narrow,
            on_net,
            ..
        } = nets;
        let Kept {
            speeds, narrows, ..
        } = kept;
        let limit = meeting.limit();
        // Wide strips only beside a slow parting, where the faces part too slowly for the
        // search to separate them at the narrow strip's rim (module doc).
        let wide = [(on_net[0], narrow[0]), (on_net[1], narrow[1])].map(|(acc, narrow)| {
            if slow {
                (allowed - acc).max(0.0)
            } else {
                narrow
            }
        });
        // Each face's narrow ends (module doc, "Narrow ends"), decided from the geometry
        // before anything is asked: no common point with its parameters there crosses.
        let ends = [(a, &nets[0], ea, on_net[0]), (b, &nets[1], eb, on_net[1])]
            .map(|(f, net, bx, acc)| narrows.ends(f, net, bx, (allowed - acc).max(0.0), budget));
        // Each face's speeds over its box, as asked (the same net in every pair).
        let face_speeds = [(a, &nets[0], ea), (b, &nets[1], eb)].map(|(f, net, bx)| {
            *speeds
                .entry((f.id(), false, box_key(bx)))
                .or_insert_with(|| band::axis_speeds(net, bx))
        });
        // On a pair meeting only at shared vertices, the sides along the curve edges that end
        // there are cut wide (module doc, "Rim strips"; row PF2470), chosen from the topology
        // before anything is asked.
        let at_corners: Vec<VertexId> = if shared.is_empty() {
            meeting.corners().iter().map(|k| k.vertex).collect()
        } else {
            Vec::new()
        };
        let loose = loosely_known([a, b], shared, narrow);
        let corner_wide = on_net.map(|acc| (allowed - acc).max(0.0));
        let [at_a, at_b] = corner_wide.map(|w| (w, at_corners.as_slice(), loose.as_slice()));
        if check_contact && at_corners.is_empty() {
            whole_boxes_apart(meeting, budget, stop, out)?;
        }
        let (ia_box, ib_box) = if check_contact && at_corners.is_empty() {
            (ea, eb)
        } else {
            let (Some(ia_box), Some(ib_box)) = (
                inner(
                    a,
                    &nets[0],
                    ea,
                    face_speeds[0].as_ref(),
                    narrow[0],
                    wide[0],
                    at_a,
                )
                .and_then(|x| narrow::less(x, &ends[0])),
                inner(
                    b,
                    &nets[1],
                    eb,
                    face_speeds[1].as_ref(),
                    narrow[1],
                    wide[1],
                    at_b,
                )
                .and_then(|x| narrow::less(x, &ends[1])),
            ) else {
                // A face wholly within its strips (or its narrow ends) scores within them
                // everywhere.
                if check_contact {
                    let (rims, at) = (meeting.edges(), (allowed, size, limit));
                    rims_touch(body, [a, b], rims, meeting.corners(), at, budget, stop, out)?;
                    return Err(Ended::Answered);
                }
                return Err(Ended::Answered);
            };
            (ia_box, ib_box)
        };
        if !shared.is_empty() {
            match ruling::scan(budget, stop, |share| {
                ruling::past_end([(a, corner_wide[0]), (b, corner_wide[1])], share, stop)
            }) {
                Ok(true) => return Err(Ended::Answered),
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        Ok(Self {
            ends,
            face_speeds,
            at_corners,
            boxes: [ia_box, ib_box],
        })
    }
}

/// The shared edges known to their faces no nearer than the narrow strips are wide, whose sides
/// are cut wide too (module doc, "Rim strips"; row PF1992).
/// Between two analytic faces the narrow strips stand: a wider cut only moves the search's cell
/// edges there (two tubes at a bend's end were no longer decided).
fn loosely_known([a, b]: [Face<'_>; 2], shared: &[EdgeId], narrow: [f64; 2]) -> Vec<EdgeId> {
    let traced = [a, b].map(|f| matches!(f.surface(), Surface::Procedural(_)));
    (shared.iter().copied())
        .filter(|_| traced.contains(&true))
        .filter(|&e| {
            let known = |f: Face<'_>| {
                f.uses().filter(|u| u.edge().id() == e).any(|u| {
                    crate::gaps::stated(u.bound(), 0.0)
                        .max(crate::gaps::stated(u.edge().accuracy(), 0.0))
                        > narrow[0].min(narrow[1])
                })
            };
            known(a) || known(b)
        })
        .collect()
}

/// Ends a pair asked whole for its contact whose two trimmed faces are proved apart.
fn whole_boxes_apart(
    meeting: &Meeting<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), Ended> {
    let &Meeting {
        a,
        b,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let [ba, bb] = &meeting.bounds;
    // A rim strip can rule out a crossing, but it contains precisely
    // the edge and corner witnesses needed for shell contact.
    // At an existing point joint, keep the corner strips chosen
    // above. A tangency there belongs to the recorded vertex.
    // Faces proved apart hold no witness of either kind, and are not asked: an ask over a
    // whole rim can end on the rim's own curve, where the branch only touches the ask's
    // side and the intersector refuses it (row PF6567). A witness lies within the
    // allowance of each face, and each face's rim within it of the rim's edges.
    // Not where both faces fill their windows: no part of a window is trimmed away for a
    // branch to lie in, and the cells would only do the intersector's work before it.
    // Chosen from the two trims before either is asked; it clears no pair by itself.
    // perf: each boundary pcurve enclosed once a face, against up to `PAIRS` pairs of cells.
    let filled = || {
        [(ba, ea), (bb, eb)].iter().all(|(rim, window)| {
            let &(seen, filled) = rim
                .fills
                .get_or_init(|| (*window, parted::fills(rim, *window)));
            if seen == *window {
                filled
            } else {
                parted::fills(rim, *window)
            }
        })
    };
    if !filled() {
        match parted::parted(
            [a, b],
            [ea, eb],
            &[],
            4.0 * allowed,
            parted::PAIRS,
            budget,
            stop,
        ) {
            Ok(true) => return Err(Ended::Answered),
            Ok(false) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    Ok(())
}
