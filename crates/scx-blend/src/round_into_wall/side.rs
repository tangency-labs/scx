// Written for solidcorex. Apache-2.0.
//! What [`super::plan`] reads of one flat face beside a pick: the face itself ([`Ground`]), and the feet of the
//! walls that stand on it ([`Footing`]).
//!
//! Every step of a plan reads the face as one [`Side`]. The steps that need no run of feet are here: the columns of
//! walls carried on as their own solids ([`cone_columns`]) and the walls the picks end on ([`end_feet`]).
//! What a run comes to, if it gets no column, is a [`Left`].

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Plane, Surface};

use super::{
    ABOVE, Carried, Chain, Cones, Deep, Foot, Groups, REACH, Reached, RoundWall, Wall, WallColumn,
    beside, blended, carried_wall, edge_point, ends, far_run, fronts, rect_of, standing, wall_of,
    whole_foot,
};
use crate::BlendOptions;
use crate::carry_on::concave_edge;
use crate::fill_past_rim::{frame_square_to, seen};
use crate::flat::Halt;
use crate::insert::InsertError;
use crate::opening::{self, Bound};
use crate::past_opening::faces_of;
use crate::short_box::Stretch;

/// How deep the blend of a pick is on a face of its edge.
pub(super) type ReachOf<'a> = dyn Fn(EdgeId, FaceId, &mut Cx<'_>) -> Result<Deep, InsertError> + 'a;

/// What a plan is asked ([`super::plan`]), and what is read once for all its faces.
pub(super) struct Asked<'a> {
    pub(super) body: &'a Brep,
    pub(super) picked: &'a [EdgeId],
    pub(super) opts: &'a BlendOptions,
    pub(super) size: f64,
    pub(super) carry: Cones,
    pub(super) stand: bool,
    pub(super) judged: &'a [Reached],
    /// The ends that stop on their front's plane whatever stands at the others ([`fronts::stopping`]).
    pub(super) fronts: &'a fronts::Fronts,
    pub(super) reach: &'a ReachOf<'a>,
    /// The picks joined end to end, read where `stand`.
    pub(super) groups: &'a Groups,
    /// Where the picks end ([`pick_tips`]).
    pub(super) tips: &'a BTreeSet<VertexId>,
    /// The document's.
    pub(super) resolution: f64,
    /// That of the columns ([`WallColumn::tolerance`]).
    pub(super) tolerance: f64,
}

impl Asked<'_> {
    /// The front the blend of `pick` stops on where it meets `foot` on `face` ([`Self::fronts`]).
    pub(super) fn front_at(
        &self,
        face: FaceId,
        foot: EdgeId,
        pick: EdgeId,
    ) -> Option<fronts::Front> {
        self.fronts.get(&(face, foot, pick)).copied()
    }
}

/// The vertices the picks end at, for the cones planned there alone ([`Cones::AtEnds`]); empty for any other `carry`.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn pick_tips(
    body: &Brep,
    picked: &[EdgeId],
    carry: Cones,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<VertexId>, InsertError> {
    // where the picks end, for the cones planned there alone
    let mut tips = BTreeSet::new();
    if carry == Cones::AtEnds {
        let mut budget = cx.budget();
        for &q in picked {
            opening::pay(&mut budget, cx.stop)?;
            tips.extend(ends(body, q).into_iter().flatten());
        }
        cx.scratch.note_charged(budget.used());
    }
    Ok(tips)
}

/// A flat face beside a pick.
pub(super) struct Ground<'a> {
    pub(super) f: FaceId,
    /// Its plane, as the body holds it.
    pub(super) natural: &'a Plane,
    pub(super) origin: Point3,
    /// The face's outward normal.
    pub(super) up: Vec3,
    /// Whether `up` runs against the plane's own normal.
    pub(super) against: bool,
    /// The frame on the face, its z axis `up`.
    pub(super) frame: Frame,
    /// Its loops' uses, in order: each edge with whether the loop runs against it.
    pub(super) edges: Vec<(EdgeId, bool)>,
    /// The picks that may stand on a wall here ([`standing`]), and the others.
    pub(super) clear: Vec<EdgeId>,
    pub(super) held: Vec<EdgeId>,
}

impl<'a> Ground<'a> {
    /// The face `f` of `asked`'s body; `None` where it isn't flat.
    pub(super) fn of(asked: &Asked<'a>, f: FaceId) -> Option<Self> {
        let Asked {
            body,
            picked,
            stand,
            groups,
            ..
        } = *asked;
        let Ok(plane) = scx_bodyq::outward_plane(body, f) else {
            return None;
        };
        let (origin, up) = (plane.point, plane.outward);
        // a forward use has its face on the left seen from the side the plane's own normal
        // points to: seen from the outward side, on the right where that is the inside
        let Some(Surface::Plane(natural)) = body.face(f).map(scx_brep::Face::surface) else {
            return None;
        };
        let against = natural.frame().z().as_vec().dot(up) < 0.0;
        let frame = frame_square_to(origin, up)?;
        // the face's loops' uses, in order: each edge with whether the loop runs against it
        let edges: Vec<(EdgeId, bool)> = body
            .face(f)?
            .uses()
            .map(|u| (u.edge().id(), u.sense() == Sense::Reversed))
            .collect();
        // the picks that may stand on a wall here, and the others
        let clear = if stand {
            standing(body, picked, groups, &edges)
        } else {
            Vec::new()
        };
        let held: Vec<EdgeId> = picked
            .iter()
            .copied()
            .filter(|q| !clear.contains(q))
            .collect();
        Some(Self {
            f,
            natural,
            origin,
            up,
            against,
            frame,
            edges,
            clear,
            held,
        })
    }
}

/// The feet of the walls that stand on a face near the picks, by how each wall is carried on.
pub(super) struct Footing {
    /// Those of the walls ruled along the face's normal, each with whether the face's loop runs against it, and
    /// those walls.
    pub(super) feet: Vec<(EdgeId, bool)>,
    pub(super) walls: Vec<Wall>,
    /// Those of the walls carried on as their own solids.
    pub(super) cones: Vec<(EdgeId, Carried)>,
    /// Those on planes square to the face (they are in `feet` too), and those on planes at any other slope and on
    /// [`RoundWall`]s.
    pub(super) planar: Vec<Foot>,
    pub(super) slanted: Vec<Foot>,
    /// Whether one of `slanted` is on a [`RoundWall`].
    pub(super) round_walls: bool,
    /// Those on every other wall, whichever way it is carried on.
    pub(super) curved: Vec<Foot>,
}

impl Footing {
    /// The feet on the face `ground`; `None` where no wall on it is carried on.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop or a defect.
    pub(super) fn of(
        asked: &Asked<'_>,
        ground: &Ground<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let Asked {
            body,
            picked,
            size,
            carry,
            stand,
            tips,
            tolerance,
            ..
        } = *asked;
        let Ground {
            f,
            up,
            ref edges,
            ref held,
            ..
        } = *ground;
        // the concave edges of the face not picked whose walls are ruled along its normal
        let mut feet = Vec::new();
        let mut walls = Vec::new();
        // under [`WallFoot::Stop`], the feet of walls carried on as their own solids
        let mut cones = Vec::new();
        // the feet on planes: square to the face, and at any other slope (row PF6516)
        let mut planar: Vec<Foot> = Vec::new();
        let mut slanted: Vec<Foot> = Vec::new();
        // whether one of them is a [`RoundWall`]
        let mut round_walls = false;
        // the feet on every other wall
        let mut curved: Vec<Foot> = Vec::new();
        for &(g, reversed) in edges {
            if picked.contains(&g) || feet.iter().any(|&(x, _)| x == g) {
                continue;
            }
            let mut budget = cx.budget();
            let concave = concave_edge(body, g, size, &mut budget, cx);
            cx.scratch.note_charged(budget.uncounted());
            if concave? != Some(true) {
                continue;
            }
            let others: Vec<FaceId> = faces_of(body, g).into_iter().filter(|w| *w != f).collect();
            let [w] = others.as_slice() else {
                continue;
            };
            // a wall a picked edge runs on is blended itself, never given back whole (a
            // pocket's next side, its rim chamfered with this one, row PF5612): the run of
            // this face's feet ends at it (an open run's end, below)
            if blended(body, *w, g, held, size, cx)? {
                continue;
            }
            if scx_bodyq::outward_plane(body, *w).is_err() && RoundWall::of(body, *w, up).is_none()
            {
                curved.push((g, *w));
            }
            if let Some(wall) = wall_of(body, *w, up, cx.promotes()) {
                if matches!(wall, Wall::Plane) {
                    planar.push((g, *w));
                }
                feet.push((g, reversed));
                walls.push(wall);
            } else if (carry == Cones::Every
                || carry == Cones::AtEnds
                    && ends(body, g).is_some_and(|vs| vs.iter().any(|v| tips.contains(v))))
                && let Some(c) = carried_wall(body, *w, g, tolerance)
            {
                // its own solid given back holds no standing pick
                if !stand || !blended(body, *w, g, picked, size, cx)? {
                    cones.push((g, c));
                }
            } else if scx_bodyq::outward_plane(body, *w).is_ok()
                || RoundWall::of(body, *w, up).is_some()
            {
                slanted.push((g, *w));
                round_walls |= RoundWall::of(body, *w, up).is_some();
            }
        }
        if feet.is_empty() && cones.is_empty() && slanted.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self {
            feet,
            walls,
            cones,
            planar,
            slanted,
            round_walls,
            curved,
        }))
    }
}

/// One flat face beside a pick with walls on it: what the steps of a plan read.
pub(super) struct Side<'a> {
    pub(super) asked: &'a Asked<'a>,
    pub(super) ground: Ground<'a>,
    /// The picks on the face.
    pub(super) on_face: Vec<EdgeId>,
    /// The corners of the body's box.
    pub(super) corners: [Point3; 8],
    /// How far along the face's outward normal a box below reaches to be past the body.
    pub(super) below: f64,
}

/// A run's column, and the run's pieces seen in the face's frame.
pub(super) type PlannedRun = (WallColumn, Vec<Segment>);

/// The box taken away below a run: its outline, how far it reaches, and the picks blended first because they stand
/// over it ([`WallColumn::standing`]).
pub(super) type Below = (Vec<Segment>, f64, Vec<EdgeId>);

/// Where the blend of each pick that a foot ends comes to its end ([`super::ends_on`]), by the foot and the pick.
pub(super) type Ended = BTreeMap<[EdgeId; 2], Option<(Bound, bool)>>;

/// Why a run gets no column.
pub(super) enum Left {
    /// It is passed over.
    Out,
    /// It is passed over and its feet are noted, as a planned leaning run's are: an upright run that holds one
    /// of them is passed over too.
    Noted,
    /// Where a blend ends isn't known, or can't be made: the whole plan is empty, whatever its other runs give.
    NoRoute,
    /// The plan ends with this.
    Failed(InsertError),
}

impl From<InsertError> for Left {
    fn from(e: InsertError) -> Self {
        Self::Failed(e)
    }
}

impl From<Halt> for Left {
    fn from(h: Halt) -> Self {
        Self::Failed(h.into())
    }
}

/// The columns of the walls `cones` carried on as their own solids.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn cone_columns(
    side: &Side<'_>,
    cones: &[(EdgeId, Carried)],
    cx: &mut Cx<'_>,
) -> Result<Vec<WallColumn>, InsertError> {
    let Asked {
        body,
        picked,
        size,
        tolerance,
        ..
    } = *side.asked;
    let Ground { f, frame, .. } = side.ground;
    let Side {
        below, ref on_face, ..
    } = *side;
    let mut columns = Vec::new();
    // a wall carried on as its own solid (a cone's foot, row PF5612): its column the
    // band's box, the box of the foot within a size (the band's width) and of the
    // face's picks within two (their band and a size to spare), over the box below and
    // the column above, in the wall's solid; not where a pick lies inside that solid
    // (it would be given back unblended)
    for &(g, c) in cones {
        if far_run(body, &[g], on_face, REACH * size, cx)? {
            continue;
        }
        let (Some(a), Some(b)) = (
            rect_of(body, &[g], &frame, size),
            rect_of(body, on_face, &frame, 2.0 * size),
        ) else {
            continue;
        };
        let (lo, hi) = (
            Point2::new(a[0].max(b[0]), a[1].max(b[1])),
            Point2::new(a[2].min(b[2]), a[3].min(b[3])),
        );
        if !(hi.x > lo.x && hi.y > lo.y) {
            continue;
        }
        let (c1, c3) = (Point2::new(hi.x, lo.y), Point2::new(lo.x, hi.y));
        let rect = vec![
            Segment::line(lo, c1),
            Segment::line(c1, hi),
            Segment::line(hi, c3),
            Segment::line(c3, lo),
        ];
        let mut budget = cx.budget();
        let mut inside_pick = Ok(false);
        for &q in picked {
            inside_pick = c.may_hold(body, q, tolerance, &mut budget, cx.stop);
            if !matches!(inside_pick, Ok(false)) {
                break;
            }
        }
        cx.scratch.note_charged(budget.uncounted());
        if inside_pick? {
            continue;
        }
        columns.push(WallColumn {
            frame,
            outer: rect.clone(),
            holes: Vec::new(),
            below,
            above: ABOVE * size,
            below_outline: rect,
            tolerance,
            face: f,
            feet: vec![g],
            ends: Vec::new(),
            carried: Some(c),
            leaning: None,
            standing: Vec::new(),
        });
    }
    Ok(columns)
}

/// A wall a pick ends on: the pick's own way, the wall's foot, and the whole of that foot where it is read.
pub(super) type EndFoot = (Vec2, EdgeId, Option<Vec<Stretch>>);

/// The walls the face's picks end on, asked only where the face has runs: `found`, or those already `boxed`.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn end_feet(
    side: &Side<'_>,
    (found, boxed): (&[Chain], &[PlannedRun]),
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Vec<EndFoot>, InsertError> {
    let Asked {
        body, picked, size, ..
    } = *side.asked;
    let Ground { f, frame, .. } = side.ground;
    let on_face = &side.on_face;
    // the walls the face's picks end on, each as the pick's own way, its foot, and the
    // whole of that foot (`None` where it is not read, which nothing is clear of)
    let mut end_walls: Vec<EndFoot> = Vec::new();
    for &q in on_face {
        for ahead in [false, true] {
            let Some(g) = beside(body, f, q, ahead, loops, cx)? else {
                continue;
            };
            if (found.is_empty() && boxed.is_empty()) || picked.contains(&g) {
                continue;
            }
            let mut budget = cx.budget();
            let concave = concave_edge(body, g, size, &mut budget, cx);
            cx.scratch.note_charged(budget.uncounted());
            // a bend that is not read may be a wall's
            if concave? == Some(false) {
                continue;
            }
            // a wall a pick runs on is blended itself: taken away with the box, as its
            // foot is no wall's (above)
            let mut next_blended = false;
            for w in faces_of(body, g) {
                next_blended |= w != f && blended(body, w, g, picked, size, cx)?;
            }
            if next_blended {
                continue;
            }
            let along = edge_point(body, q, 0.0)
                .zip(edge_point(body, q, 1.0))
                .map_or(Vec2::ZERO, |(a, b)| seen(&frame, b) - seen(&frame, a));
            end_walls.push((along, g, whole_foot(body, g, &frame)));
        }
    }
    Ok(end_walls)
}
