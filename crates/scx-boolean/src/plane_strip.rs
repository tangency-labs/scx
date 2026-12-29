// Written for solidcorex. Apache-2.0.
//! A plane crossing a plane of the other operand at an angle, on one side of the crossing
//! within the intersection tolerance of it up to an edge of its own (PF5222: the pin's
//! `wall_strips::plane_strip_witness` and `outward_plane`, #32349 and its #32502 review).
//!
//! A block's side drafted until its top edge stops `g` inside a box's wall crosses the wall
//! `g / sin θ` below that edge, and between the crossing and the edge the side lies within `g`
//! of the wall, the wall within `g` of the side. Each body runs on into the other past the
//! strip (the faces bound their bodies on the same side), so the thin wedge between the two
//! strips is real material of one operand and not of the other: it belongs to the cut's
//! leftover nowhere, to the union, and to the intersection nowhere either (the side's strip
//! bounds it). Read as one place ([`crate::classify`]'s strips), one copy stood for both and
//! the wedge, `g` thick, went with it unnamed: the union lost it and the intersection kept
//! it (`a_drafted_block_less_a_box_whose_walls_its_top_stops_a_hair_inside`, k 0.01). So the
//! two strips are not one place; each takes its own class: a cut then drops both
//! and ends the walls at the crossing, a union keeps the wall's strip and an intersection the
//! side's, as the pin builds them.
//!
//! **The class.** [`crate::classify`]'s strips read a pair as two places only where it is proved:
//! two pieces of planes, bounded by the same edges, within the operands' coincidence of each
//! other, the bodies on the same side, and one plane the farther out at every corner that tells
//! them apart. So each piece lies along the other's face on a known side of it, and it is in the
//! region the other operand has on that side of that face, wherever no other face of that operand
//! passes between the two. One that does leaves between them a region thinner than the
//! coincidence, whose place is not told: refused, naming the two faces.
//!
//! Deviation from the pin: `plane_strip_witness` finds the strip and its crossing from the piece's
//! edges, and asks for the region of a point a hundred intersection tolerances, 2e-3 mm, off it.
//! Where the operand ends nearer the strip than that, the point is in another region: a space
//! swept 2e-5 past a bevel's edge has its end wall that near, the body's strip in it read as out
//! of it, and the move was refused (PF11324).

use std::collections::BTreeSet;

use scx_brep::{Face, FaceId, FaceNode, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::classify::{Class, class_of, inside, material_back, step};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::{FaceFoot, Operands, Side, face_foot};
use crate::guard::{clear_of, feet_rounding, height_over};
use crate::imprint::Imprint;

/// The class of `side`'s piece `f` of a same-side plane strip pair of two places, `faces` the two
/// operands' faces the pieces were cut from, `farther` whether `f`'s plane is the farther out of
/// the materials (the module's proof).
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on `faces` where the piece's inner point does not stand
/// over the other face, stands on the other side of it, or another face of the other operand is not
/// proved to stay clear of the space between; those of the foot.
// perf: one walk of the piece's outline and of the other face's, and a descent of the other
// operand's face boxes about a point.
pub(crate) fn plane_strip_class(
    between: &mut Between<'_>,
    m: &Imprint,
    (side, f): (Side, FaceId),
    faces: [FaceId; 2],
    farther: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Class, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Draft);
    let ops = between.ops;
    let other = side.other();
    let g = match other {
        Side::A => faces[0],
        Side::B => faces[1],
    };
    let across = ops.of(other).face(g).ok_or_else(defect)?;
    // the outline, which the inner point is found from
    for _ in m.draft.face(f).ok_or_else(defect)?.uses() {
        step(budget, stop)?;
    }
    let at = inside(ops, m, side, f)?;
    let foot = between.foot(other, across, at, budget, stop)?;
    let back = material_back(ops.of(other), g)?;
    let refused = BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces });
    // Its height over the face, out of the material, is not beyond rounding the other way.
    let height = match across.surface() {
        Surface::Plane(p) => height_over(p.frame(), at),
        _ => return Err(refused),
    };
    let room = feet_rounding([across, across], at);
    let told = if farther == back {
        height.hi >= -room
    } else {
        height.lo <= room
    };
    let Some(foot) = foot.filter(|_| told) else {
        return Err(refused);
    };
    if !between.clear(other, g, [foot.point, at], budget, stop)? {
        return Err(refused);
    }
    // out of the material behind the face is its front
    let beside = if farther == back {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    Ok(class_of(ops.of(other), across.shell(beside).region().id()))
}

/// The most pairs of a face's cell and a part of the run [`Between::clear`] reads on a curved face: a
/// bound on the work, past which the face is not proved clear.
const PARTS: usize = 1024;

/// What stands between a piece and the face it lies along, asked for the pieces of one Boolean. The
/// first question pays for an operand's tree of face boxes, and the first of a face for its trim: an
/// operand asked before has them kept, so what is paid does not depend on who asked first.
pub(crate) struct Between<'a> {
    pub(crate) ops: Operands<'a>,
    trees: BTreeSet<Side>,
    trims: BTreeSet<(Side, FaceId)>,
}

impl<'a> Between<'a> {
    pub(crate) const fn new(ops: Operands<'a>) -> Self {
        Self {
            ops,
            trees: BTreeSet::new(),
            trims: BTreeSet::new(),
        }
    }

    /// Pays for the trim of `side`'s face `h`, once.
    fn trim(
        &mut self,
        side: Side,
        h: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        if !self.trims.contains(&(side, h.id())) {
            for _ in h.uses() {
                step(budget, stop)?;
            }
            self.trims.insert((side, h.id()));
        }
        Ok(())
    }

    /// The foot of `x` on `side`'s face `g`; `None` where it is not proved inside the face's trim.
    pub(crate) fn foot(
        &mut self,
        side: Side,
        g: Face<'_>,
        x: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceFoot>, BooleanError> {
        self.trim(side, g, budget, stop)?;
        let foot = face_foot(g, side, x, budget, stop)?;
        Ok((foot.side == Some(UvSide::Inside)).then_some(foot))
    }

    /// `side`'s faces whose boxes meet `about`, and those with none, in id order.
    fn near(
        &mut self,
        side: Side,
        about: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FaceId>, BooleanError> {
        let body = self.ops.of(side);
        if !self.trees.contains(&side) {
            for _ in body.faces() {
                step(budget, stop)?;
            }
            self.trees.insert(side);
        }
        let tree = body.face_tree();
        let mut out = Vec::new();
        for &f in tree.unboxed() {
            step(budget, stop)?;
            out.push(f);
        }
        let mut nodes: Vec<FaceNode<'_>> = tree.root().into_iter().collect();
        while let Some(n) = nodes.pop() {
            step(budget, stop)?;
            if n.bounding_box().are_disjoint(about, 0.0) {
                continue;
            }
            if let Some(two) = n.children() {
                nodes.extend(two);
                continue;
            }
            for (f, b) in n.faces() {
                step(budget, stop)?;
                if !b.are_disjoint(about, 0.0) {
                    out.push(*f);
                }
            }
        }
        out.sort_unstable();
        Ok(out)
    }

    /// Whether every face of `side`'s operand but `g` is proved not to meet the straight run between
    /// `ends`, a point of `g` and one off it. A plane does not where the run stays on one side of it,
    /// or where all of the run that can be on it is over the outside of the face's trim; a face on
    /// another surface where every cell of it that the trim does not leave out stands apart from the
    /// run, both halved until they do. The feet of the two ends say nothing of what is between them.
    pub(crate) fn clear(
        &mut self,
        side: Side,
        g: FaceId,
        ends: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        // a place of the run is computed from its ends
        let room = gamma(8) * (ends[0].to_vec().length() + ends[1].to_vec().length());
        let Some(about) = part(ends, [0.0, 1.0], room) else {
            return Ok(false);
        };
        for h in self.near(side, &about, budget, stop)? {
            if h == g {
                continue;
            }
            let Some(face) = self.ops.of(side).face(h) else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            self.trim(side, face, budget, stop)?;
            let clear = if let Surface::Plane(p) = face.surface() {
                step(budget, stop)?;
                clear_of(face, ends[0], ends[1]) || {
                    // a run nearly in the plane: the whole of it
                    let [u, v] = p.foot_over(&about, 0.0);
                    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
                        .is_some_and(|cell| face.side_of_cell(cell) == Some(UvSide::Outside))
                }
            } else {
                stands_apart(face, ends, room, budget, stop)?
            };
            if !clear {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// A box of the run between `ends` from the fraction `s` to `t` of it, `room` wider.
fn part(ends: [Point3; 2], [s, t]: [f64; 2], room: f64) -> Option<Extent3d> {
    let at = |s: f64| ends[0] + (ends[1] - ends[0]) * s;
    Extent3d::spanning(at(s), at(t))?.expanded(room)
}

/// Whether the face `h` is proved to stand apart from the run between `ends` ([`Between::clear`]),
/// within [`PARTS`] readings, each paid for before it is made.
pub(crate) fn stands_apart(
    h: Face<'_>,
    ends: [Point3; 2],
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(cover) = h.uv_cover() else {
        return Ok(false);
    };
    let mut parts = vec![(cover, [0.0, 1.0])];
    let mut read = 0;
    while let Some((cell, [s, t])) = parts.pop() {
        step(budget, stop)?;
        read += 1;
        if read > PARTS {
            return Ok(false);
        }
        // a net's box reads all of the net, however small the cell
        budget.charge(h.surface().box_work(cell) as u64)?;
        stop.check()?;
        let (Some(on), Some(run)) = (h.surface().box_over(cell), part(ends, [s, t], room)) else {
            return Ok(false);
        };
        if on.are_disjoint(&run, 0.0) || h.side_of_cell(cell) == Some(UvSide::Outside) {
            continue;
        }
        if run.size().length() > on.size().length() {
            let half = 0.5 * (s + t);
            parts.extend([(cell, [s, half]), (cell, [half, t])]);
            continue;
        }
        let (lo, mid, hi) = (cell.min(), cell.mid(), cell.max());
        for (x, y) in [
            ([lo.x, mid.x], [lo.y, mid.y]),
            ([mid.x, hi.x], [lo.y, mid.y]),
            ([lo.x, mid.x], [mid.y, hi.y]),
            ([mid.x, hi.x], [mid.y, hi.y]),
        ] {
            let Some(quarter) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) else {
                return Ok(false);
            };
            parts.push((quarter, [s, t]));
        }
    }
    Ok(true)
}
