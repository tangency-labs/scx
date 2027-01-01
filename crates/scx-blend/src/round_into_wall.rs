// Written for solidcorex. Apache-2.0.
//! A convex blend whose contact line on a flat face runs off that face across a concave edge
//! into a wall standing on it, built as the part is drawn: the blend on the part without the
//! walls' solid, the part's material within each wall carried on through the face given back
//! (row `PF5313`, the pin's `blend::round_into_wall` and solidcore-ops
//! `round_into_wall::blend_into_walls`, tangency-labs/solidcore#3466, T-6921).
//!
//! A disc's bottom rim rounded where a boss stands on the bottom face near the rim: the bottom
//! face between the rim and the boss's foot is narrower than the round, so the round's contact
//! line on it would lie inside the boss's foot. The blend refuses the round there (its rail
//! runs into the material, [`InsertError::IntoMaterial`], answered as too large), and where
//! the boss's foot touches the rim, so the face narrows to a point, as a face that no blend
//! fits ([`InsertError::FaceClosesToPoint`]). The round users draw is the round of the disc,
//! kept at its radius, cut off by the boss's wall carried on up into the disc: the boss stays
//! whole, and the round dies out where the wall meets the rim.
//!
//! [`plan`] finds where that applies and measures it. For each flat face beside a picked edge,
//! the concave edges of that face that are not picked and whose other face (the wall) is ruled
//! square to the face (a plane square to it or a cylinder about an axis square to it, read
//! exactly, or a NURBS surface of extrusion along its normal) are the feet of walls the blend
//! can run into. Joined end to start as the face's loops run them (the face on their left, the
//! walls on their right), they make runs: a closed run turning clockwise is a boss's foot (the
//! wall within it), one turning counter-clockwise a pocket's sides round the face (the wall
//! outside it), and an open run whose ends meet edges where the part falls away is a wall
//! running off the face (a step; the wall past it). A run within the blend's reach of a picked
//! edge is planned as a [`WallColumn`]: the region the wall stands on in the face's plane, and
//! how far the column reaches either side of the face. The pin takes closed loops only and
//! skips none of them; scx's beyond-pin cases (row `PF5378`): the open run and the pocket's
//! sides, where the blend touches the wall's foot and the face narrows to a point (the pin
//! refuses those, `FaceClosesToPoint`).
//! [`blend_into_walls`] then:
//!
//! 1. cuts from the part the box below each run: its box grown by [`GROW`] sizes, from the
//!    face along its outward normal past the part (the walls' solid, and anything else of the
//!    part on that side within it, given back whole at the end; no side of the box lies on a
//!    wall, so the cut meets no wall along a face);
//! 2. blends the picked edges, found again through their middles and with every other piece the box's
//!    sides cut them in ([`crate::pick_pieces`]), on that part, as asked;
//! 3. joins back on what the part had within each box below, and within each run's column
//!    from the face to [`ABOVE`] sizes into the face's material.
//!
//! The material within a column is then the part's, untouched; outside every column it is the
//! blend on the part without the walls. So the blend keeps its size and stops on each wall
//! carried on through the face.
//!
//! Tried after the blend's refusal, where the pin tries it (after the pinched wall's turns,
//! before the run-out): the pin's own retry, each face it makes owing [`Owed::PinRetry`]
//! (RD row of `PF5313`). Every step that gives nothing (no plan, a prism, a Boolean, the edges
//! not found again, the blend on the part without the walls refused) leaves the blend's own
//! refusal standing; a stop, the budget or a defect of a blend within it ends the route with its
//! own cause.
//!
//! pin-shape: the pin sweeps the loop's 3D pieces moved [`ABOVE`] sizes into the material
//! along the face's normal, and marks the made faces with an attribute carried through the
//! joins; here the loop is a planar region in a frame on the face extruded over a span, and the
//! made faces are followed through the composed [`Changes`].
//!
//! **Leaning walls** (row `PF6516`, the pin's #34792): a wall that is a plane at any slope to
//! the face (an overhang leaning over it) is carried on along its own plane, as the half-space
//! on its material side. Such feet, with the square planar walls' feet that close no loop,
//! joined end to end, make a run ([`runs`]) whose column is the box from the face to [`ABOVE`]
//! sizes in, cut to the walls' half-spaces ([`Leaning`]): their common part where every foot
//! lies on the material side of the others (an overhang with its end), their union where the run
//! wraps round a gap. A blend refused at a corner, not as running into a wall, is built here
//! only where such a wall's foot leaves the picked edge at that corner (the pin's `leaning_only`,
//! its refusal for no room there).
//!
//! **Round walls along the face** (row `PF12540`, the pin's #39200): an arm that runs into a round
//! upright hub meets it in a straight foot along the hub's axis, and where the hub is a little
//! lower than the arm the hub's top runs on from there under the arm's edge. A round that
//! reaches below that top runs into the hub. The hub's side is a cylinder about an axis along the
//! face, so it is no wall ruled along the face's normal; it joins the runs of planes and is carried on
//! as its own cylinder ([`RoundWall`]), and the column is what lies in all of them: the hub as
//! it would stand there without the arm. The floor under the hub, which the blend does not come near,
//! takes no part ([`carried_run`]).
//!
//! **A round's end on a wall that stands there** (row `PF12843`): step 1 leaves the wall level with the
//! face, and there [`crate::SurfaceExtension`] would choose what closes the round. The wall is there
//! in the part as drawn, so the round ends on it under every choice, also where the wall is
//! divided into faces there ([`standing`]).
//!
//! **Walls whose edges were rounded first** (issue 3436): an earlier round parts two leaning walls' feet
//! by its arc. They are one run all the same ([`rounded_runs`]), and the round is carried on with them
//! as its own cylinder ([`Rounded`]). Where what lies between two walls is no such round, the walls are
//! planned without it if the blend stays clear of it, else not at all. The pin carries on each wall
//! alone, which gives back what the round takes past the other.
//!
//! The pin's third wall kind, a surface of extrusion along the face's normal: scx holds no
//! `SurfOfExtrusion` kind, so it is a NURBS wall whose net is one (`net_is_extrusion`), its foot
//! cut into the segments of its spans.

use std::collections::{BTreeMap, BTreeSet};
use std::convert::Infallible;

use scx_bodyq::{BodyqError, closest_to_point};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Mm, Report, Warning, WarningKind, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, KeptIndex, Operand, Origin,
    VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment, nurbs_segments};
use scx_surface::{Plane, Surface};

mod fronts;
mod other_ends;
mod run_into;
mod standing;

use crate::balance::noted;
use crate::behind_front::{Behind, Fold, behind, end_of};
use crate::carry_on::{Wedge, concave_edge, failed, own, stopped, stops, wedge};
use crate::edge_reach::{Found, Framed, Over, PIECES, lowest_over};
use crate::fill_past_rim::{self, Ruling, SQUARE, analytic_of, frame_square_to, seen};
use crate::flat::Halt;
use crate::insert::{Blended, InsertError, MadeFace, RunOutWhy};
use crate::opening::{self, Bound};
use crate::past_opening::{
    edge_middle, edge_middle_along, edges_beside, edges_through, faces_at, faces_of, op, prism,
    then,
};
use crate::short_box::{Stretch, clear_of, short_of, spread, stretches};
use crate::straight_on::reading;
use crate::{
    BlendAsk, BlendOptions, Chamfer, CornerAt, EdgeOverflow, EndStyle, RunOnWhy, SetBack, Size,
    WallFoot,
};

/// How far past a picked edge, in blend sizes, a wall's foot can be for the blend to run into
/// it (the pin's `REACH`): the contact line on the face lies the size times the cotangent of
/// half the edge's angle from the edge, at most twice the size for an edge of 53 degrees or
/// more; three sizes take sharper edges too. A loop past it is not planned.
pub const REACH: f64 = 3.0;

/// How far the column reaches into the face's material, in blend sizes (the pin's `ABOVE`):
/// past the contact line on the picked edge's other face for an edge of 37 degrees or more
/// (`cot(18.5 deg) = 3`).
pub const ABOVE: f64 = 3.0;

/// How far the box below reaches past a wall loop, in blend sizes: past the farthest contact
/// line the plan takes ([`REACH`] sizes), with a size to spare. The pin grows it by one size,
/// enough for a boss (the walls past the box stand away from the blend); a wall carried on past
/// the face's edge (a step, a pocket's sides) stands on past the box, and the blend's contact
/// line, which reaches a size past a foot the edge touches, would touch the foot left standing
/// at one size (row `PF5378`).
pub const GROW: f64 = REACH + 1.0;

/// Samples along each piece of a loop (the pin's `SAMPLES`). Whether a wall is near enough to
/// be planned is not read from them: a long foot's nearest place can lie between two.
const SAMPLES: u32 = 16;

/// How closely the distances of columns that compete are found, in sizes ([`near_run`]).
const NEAR_FINE: f64 = 1.0 / 1024.0;

/// How a wall stands on the face: its foot a line, an arc of the cylinder whose axis runs
/// through `origin`, or a curve of a surface of extrusion.
#[derive(Debug, Clone, Copy)]
enum Wall {
    Plane,
    Cylinder { origin: Point3 },
    Extrusion,
}

/// A wall loop the blend runs into, as the columns [`blend_into_walls`] builds from it (the
/// pin's `WallColumn`).
#[derive(Debug, Clone)]
pub(crate) struct WallColumn {
    /// The frame on the face's plane, its z axis the face's outward normal (from the face
    /// towards the walls).
    frame: Frame,
    /// The outline of the region the wall stands on, in the frame, within the box below: the
    /// loop's pieces (a boss), the box's outline (a pocket's sides, the loop its hole) or an
    /// open run closed round the box on the wall's side (a step).
    outer: Vec<Segment>,
    /// The region's holes: the loop of a pocket's sides.
    holes: Vec<Vec<Segment>>,
    /// How far along the outward normal from the face the box below reaches: past the body.
    below: f64,
    /// How far against the outward normal (into the face's material) the column reaches.
    above: f64,
    /// The box below's outline in the frame: the run's box grown by [`GROW`] sizes, or, for an
    /// open run where that box would hold a picked edge above the face (a pocket's rim
    /// chamfered all round, its floor the wall: the other sides' rims), the region past the run
    /// in it ([`WallColumn::outer`]), so the box below holds walls only (row PF5612).
    below_outline: Vec<Segment>,
    /// How near an edge of the part without the walls is to a picked edge's middle to be that
    /// edge found again: the larger of the body's tolerance and a millionth of the size.
    tolerance: f64,
    /// The face the walls stand on, and the feet of the run the column is built from: what a
    /// judged contact ([`Reached`]) is matched against.
    face: FaceId,
    feet: Vec<EdgeId>,
    /// The walls of the run whose feet end a picked edge.
    ends: Vec<EndWall>,
    /// A wall not ruled along the face's normal, carried on as its own solid: the column
    /// is then the box below and above together (`outer`, over `[-above, below]`)
    /// intersected with that solid (row PF5612, coordinator ruling 12-19, t2's 1218zzCB).
    carried: Option<Carried>,
    /// Planar walls at any slope, each carried on along its own plane: the column above the
    /// face is then the box `outer` cut to their half-spaces (row PF6516).
    leaning: Option<Leaning>,
    /// The picks standing low on the wall's side, over the box below and too near the face for
    /// a box under them (a low step's own top edge, row PF6819): blended first, on the part as
    /// drawn, so what the box and the column give back is that part.
    standing: Vec<EdgeId>,
}

/// The walls of a run of straight feet with one that leans over the face or is round along it
/// (rows PF6516 and PF12540, the pin's `WallColumn::half_spaces`).
#[derive(Debug, Clone)]
struct Leaning {
    /// Each wall's plane, by a point of its foot and its unit normal into its material there: a
    /// round wall's is the plane that touches it along its foot, and it stands in [`Self::round`]
    /// too.
    walls: Vec<(Point3, Vec3)>,
    /// The round walls, each with its place in `walls`.
    round: Vec<(usize, RoundWall)>,
    /// The earlier rounds on the walls' edges, carried on with them.
    rounds: Vec<Rounded>,
    /// Whether the walls' material is their half-spaces' common part, not their union (the
    /// pin's `convex`).
    convex: bool,
    /// The stations of a picked edge beside which the walls stand, where the blend was read to run
    /// beside them ([`crate::side_trim`], row PF8917): a point, the unit direction along the edge,
    /// and how far along it from the point the walls' feet run. Past that the walls keep nothing.
    until: Option<(Point3, Vec3, f64)>,
    /// Whether this is one flat wall on one straight foot that ends several picks: its plane alone, whole,
    /// bounds the blend of each of them (row PF13424).
    holds_all: bool,
}

/// A cylinder about an axis along the face (an upright round hub, seen from the side of an arm that
/// runs into it): it meets the face in straight feet, and is carried on through it as itself.
#[derive(Debug, Clone, Copy)]
struct RoundWall {
    /// The cylinder's own frame, so what is carried on lies on the wall as it is held.
    frame: Frame,
    radius: Length,
    /// Whether the material lies inside it.
    inside: bool,
}

impl RoundWall {
    /// The cylinder wall `w` where its axis lies along the face of outward normal `up`.
    fn of(body: &Brep, w: FaceId, up: Vec3) -> Option<Self> {
        let Surface::Cylinder(c) = body.face(w)?.surface() else {
            return None;
        };
        let along = c.frame().z().as_vec().dot(up).abs() <= SQUARE;
        let read = scx_bodyq::cylinder_face(body, w).ok()?;
        along.then_some(Self {
            frame: *c.frame(),
            radius: read.radius,
            inside: read.material_toward_axis,
        })
    }

    /// From the axis to `p`, square to the axis.
    fn off_axis(&self, p: Point3) -> Vec3 {
        let (o, a) = (self.frame.origin(), self.frame.z().as_vec());
        (p - o) - a * (p - o).dot(a)
    }

    /// How far `p` lies within the wall's material; negative outside it.
    fn depth(&self, p: Point3) -> f64 {
        let deep = self.radius.mm() - self.off_axis(p).length();
        if self.inside { deep } else { -deep }
    }

    /// The unit normal into the wall's material at `p` on it.
    fn inward(&self, p: Point3) -> Option<Vec3> {
        let out = Vec3::from(self.off_axis(p).normalized()?);
        Some(if self.inside { -out } else { out })
    }

    /// The wall's material within `slab`. `None` where the cylinder is not made or a Boolean gives
    /// nothing.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn cut(&self, slab: &Brep, cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
        let Some(b) = slab.bounding_box() else {
            return Ok(None);
        };
        let (o, a) = (self.frame.origin(), self.frame.z().as_vec());
        let along = b.corners().map(|p| (p - o).dot(a));
        let lo = along.into_iter().fold(f64::INFINITY, f64::min) - self.radius.mm();
        let hi = along.into_iter().fold(f64::NEG_INFINITY, f64::max) + self.radius.mm();
        let Ok(base) = Frame::from_axes(o + a * lo, self.frame.x().into(), a) else {
            return Ok(None);
        };
        let made = scx_make::cylinder(&base, self.radius, Length::from_mm(hi - lo), cx);
        let whole = match made {
            Ok(made) => made.body,
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => return Ok(None),
        };
        let how = if self.inside {
            BooleanOp::Intersect
        } else {
            BooleanOp::Subtract
        };
        Ok(op(slab, &whole, how, cx)?.map(|d| d.body))
    }
}

/// An earlier round of a wall's edge, carried on through the face as the cylinder it is: it parts
/// the walls' feet by its arc, but they are the walls of one solid. Its material is what lies
/// within the arc and behind the tangents at the arc's two ends. A wall the round is tangent to
/// lies in such a tangent. Where two rounds meet with no wall left between them, each arc runs on
/// to the plane both are tangent to ([`Rounded::meet`]): farther in, the ridge between them
/// lies elsewhere on them.
#[derive(Debug, Clone, PartialEq)]
struct Rounded {
    /// The arc's feet on the face, in its pieces.
    feet: Vec<EdgeId>,
    /// The cylinder's axis: a point, and the unit direction about which `out` turns.
    axis: (Point3, Vec3),
    radius: f64,
    /// The unit normals out of the material at the arc's two ends, the second counter-clockwise
    /// from the first about the axis, by less than half a turn.
    out: [Vec3; 2],
}

impl Rounded {
    /// The round with the foot `foot` on its face `w`; `None` where that is no cylinder with its
    /// material inside, or one that lies along the face of outward normal `up`, or an arc that is
    /// next to nothing or half a turn. A cylinder written as a spline is read as one
    /// ([`analytic_of`]).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn read(
        body: &Brep,
        (foot, w): Foot,
        up: Vec3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        opening::pay(budget, cx.stop)?;
        let c = match body.face(w).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => *c,
            Some(Surface::Nurbs(_)) if cx.promotes() => {
                let read = analytic_of(body, w, budget, cx.stop).map_err(|why| match why {
                    fill_past_rim::Halt::Exhausted(x) => Halt::Exhausted(x),
                    fill_past_rim::Halt::Stopped => Halt::Stopped,
                });
                match read? {
                    Some(Surface::Cylinder(c)) => c,
                    _ => return Ok(None),
                }
            }
            _ => return Ok(None),
        };
        let (o, a, radius) = (
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        );
        if a.dot(up).abs() < THROUGH {
            return Ok(None);
        }
        let out_at = |s: f64| -> Option<Vec3> {
            let d = edge_point(body, foot, s)? - o;
            Some((d - a * d.dot(a)).normalized()?.into())
        };
        let (Some(from), Some(mid), Some(onto), Some(p)) = (
            out_at(0.0),
            out_at(0.5),
            out_at(1.0),
            edge_point(body, foot, 0.5),
        ) else {
            return Ok(None);
        };
        let normal = match scx_bodyq::outward_normal_near(body, w, p, budget, cx.stop) {
            Ok(n) => n,
            Err(why) => {
                failed(why, foot, cx)?;
                None
            }
        };
        // the material inside the cylinder, and the arc the way through its middle
        if normal.is_none_or(|n| n.dot(mid) <= 0.0)
            || from.cross(mid).dot(a) * mid.cross(onto).dot(a) <= 0.0
            || from.cross(onto).dot(a) * from.cross(mid).dot(a) <= 0.0
            || from.cross(onto).length() < BENT
        {
            return Ok(None);
        }
        let a = if from.cross(onto).dot(a) < 0.0 {
            a * -1.0
        } else {
            a
        };
        Ok(Some(Self {
            feet: vec![foot],
            axis: (o, a),
            radius,
            out: [from, onto],
        }))
    }

    /// Whether `p` lies outside the round's material by more than `tol`.
    fn lacks(&self, p: Point3, tol: f64) -> bool {
        let (o, a) = self.axis;
        let d = p - o;
        let d = d - a * d.dot(a);
        let [from, onto] = self.out;
        if from.cross(d).dot(a) > 0.0 && d.cross(onto).dot(a) > 0.0 {
            d.length() > self.radius + tol
        } else {
            d.dot(from).max(d.dot(onto)) > self.radius + tol
        }
    }

    /// Whether the whole foot `g` is proved to lie nowhere outside the round's material by more than `tol`:
    /// the round's own foot lies on it, and of any other the hulls of its pieces do, halved where one does
    /// not. The material is convex, so it holds all that is between points it holds. `false` proves nothing.
    /// Each piece is paid.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop or a defect.
    fn holds(
        &self,
        body: &Brep,
        g: EdgeId,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        opening::pay(budget, cx.stop)?;
        let own = self.feet.len() as u64;
        budget.charge(own).map_err(Halt::Exhausted)?;
        if self.feet.contains(&g) {
            return Ok(true);
        }
        let Some((curve, over)) = curve_over(body, g) else {
            return Ok(false);
        };
        let mut parts = vec![(over.min(), over.max())];
        let mut read = 0_usize;
        while let Some((a, b)) = parts.pop() {
            read += 1;
            if read > MOST_PIECES {
                return Ok(false);
            }
            // (a hull's point is known to `off` along each axis)
            let inside = |hull: &[Point3], off: f64| {
                off.is_finite() && !hull.iter().any(|&p| self.lacks(p, tol - 2.0 * off))
            };
            match curve.walk_hull(a, b, budget, cx.stop, inside) {
                Ok(Some(true)) => continue,
                Ok(Some(false)) => {}
                Ok(None) => return Ok(false),
                Err(why) => {
                    failed(why, g, cx)?;
                    return Ok(false);
                }
            }
            let mid = 0.5 * (a + b);
            if !(a < mid && mid < b) || self.lacks(curve.point(mid), tol) {
                return Ok(false);
            }
            parts.extend([(mid, b), (a, mid)]);
        }
        Ok(true)
    }

    /// Which end of the arc is at the point `p` of its foot.
    fn end_at(&self, p: Point3) -> usize {
        let d = p - self.axis.0;
        usize::from(d.dot(self.out[1]) > d.dot(self.out[0]))
    }

    /// Whether the arc is one that can be carried on: less than half a turn, more than next to
    /// nothing.
    fn turns(&self) -> bool {
        self.out[0].cross(self.out[1]).dot(self.axis.1) >= BENT
    }

    /// Puts what the rounds `a` and `b`, one after the other at the point `p` of their feet, are
    /// together at the end of `rounds`, which `a` was: two pieces of one cylinder as one round,
    /// else each run on to the plane both are tangent to on the outside of `p`, the wall they left
    /// nothing of. `false` where there is no such plane.
    fn meet(rounds: &mut Vec<Self>, mut b: Self, p: Point3, tol: f64) -> bool {
        let Some(mut a) = rounds.pop() else {
            return false;
        };
        let (i, j) = (a.end_at(p), b.end_at(p));
        let (Some(&na), Some(&nb)) = (a.out.get(i), b.out.get(j)) else {
            return false;
        };
        let ((oa, da), (ob, db)) = (a.axis, b.axis);
        let off = ob - oa;
        let across = off - da * off.dot(da);
        let cross = da.cross(db);
        let along = cross.length() <= SQUARE;
        if along && across.length() <= tol && (a.radius - b.radius).abs() <= tol {
            let (Some(end), Some(&far)) = (a.out.get_mut(i), b.out.get(1 - j)) else {
                return false;
            };
            *end = far;
            a.feet.extend(b.feet);
            let turns = a.turns();
            rounds.push(a);
            return turns;
        }
        let outside = na + nb;
        // the plane's normal: square to both axes, or for parallel ones that at which the two
        // cylinders reach equally far
        let m = if along {
            let far = across.length();
            let on = (a.radius - b.radius) / far;
            if !(far > tol && on.abs() < 1.0) {
                return false;
            }
            let d = across * (1.0 / far);
            let up = da.cross(d);
            let up = if up.dot(outside) < 0.0 { up * -1.0 } else { up };
            d * on + up * (1.0 - on * on).sqrt()
        } else {
            let m = cross * (1.0 / cross.length());
            if m.dot(outside) < 0.0 { m * -1.0 } else { m }
        };
        // how far each cylinder reaches along it, both seen from `p`
        let reach = |r: &Self| (r.axis.0 - p).dot(m) + r.radius;
        if (reach(&a) - reach(&b)).abs() > 4.0 * tol {
            return false;
        }
        if let (Some(ea), Some(eb)) = (a.out.get_mut(i), b.out.get_mut(j)) {
            (*ea, *eb) = (m, m);
        }
        // the plane lies past the ridge on both
        let past = |r: &Self, end: usize, n: Vec3| {
            let sign = if end == 1 { 1.0 } else { -1.0 };
            n.cross(m).dot(r.axis.1) * sign >= 0.0 && r.turns()
        };
        let held = past(&a, i, na) && past(&b, j, nb);
        rounds.push(a);
        rounds.push(b);
        held
    }

    /// Runs the round's end at the point `p` of its feet on to where it is tangent to the direction
    /// of the wall through `p` with the unit normal `into` into its material, so that the wall's own
    /// half-space cuts the round at every depth. `false` where the wall turns the other way there,
    /// or lies square to the axis.
    fn end_at_wall(&mut self, into: Vec3, p: Point3) -> bool {
        let (end, a) = (self.end_at(p), self.axis.1);
        let Some(m) = (into * -1.0 - a * a.dot(into * -1.0)).normalized() else {
            return false;
        };
        let m = Vec3::from(m);
        let Some(n) = self.out.get_mut(end) else {
            return false;
        };
        let sign = if end == 1 { 1.0 } else { -1.0 };
        let on = n.cross(m).dot(a) * sign >= 0.0 && n.dot(m) > 0.0;
        *n = m;
        on && self.turns()
    }

    /// Which end of the arc lies on the wall through `at` with the unit normal `into` into its
    /// material, tangent to it.
    fn end_on_wall(&self, (at, into): (Point3, Vec3), tol: f64) -> Option<usize> {
        self.out.iter().position(|&out| {
            (out + into).length() <= SQUARE.max(tol / self.radius)
                && ((at - self.axis.0).dot(into) + self.radius).abs() <= tol
        })
    }

    /// The round's material as a block that reaches past every point of `corners`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn block(&self, corners: &[Point3; 8], cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
        let (o, a) = self.axis;
        let (mut lo, mut hi, mut wide) = (f64::INFINITY, f64::NEG_INFINITY, self.radius);
        for c in corners {
            let d = *c - o;
            (lo, hi) = (lo.min(d.dot(a)), hi.max(d.dot(a)));
            wide = wide.max((d - a * d.dot(a)).length());
        }
        let Some(frame) = frame_square_to(o, a) else {
            return Ok(None);
        };
        let [from, onto] = self.out;
        // back from the arc along its tangents, as far as the wedge of the two holds the corners
        let far = 4.0 * wide / from.cross(onto).length();
        let (back, on) = (from.cross(a) * far, a.cross(onto) * far);
        let (p, q) = (from * self.radius, onto * self.radius);
        let [p0, p1, p2, p3, p4] =
            [p + back, p, q, q + on, p + back + on].map(|v| seen(&frame, o + v));
        let outline = vec![
            Segment::line(p0, p1),
            Segment::arc(Point2::new(0.0, 0.0), p1, p2, Sense::Forward),
            Segment::line(p2, p3),
            Segment::line(p3, p4),
            Segment::line(p4, p0),
        ];
        prism(&frame, outline, Vec::new(), [lo - wide, hi + wide], cx)
    }
}

/// The least sine of the angle an earlier round turns through for it to be carried on
/// ([`Rounded`]): its block is as long as the box over that sine.
const BENT: f64 = 1e-2;

/// The most pieces of a foot read to prove a round holds it ([`Rounded::holds`]).
const MOST_PIECES: usize = 4096;

/// A wall whose foot ends a picked edge. It ends the blend in either wall-foot setting: past the
/// edge's end, what lies on its material's side is given back, to past the part (the blend runs on
/// there with the wall gone, along an edge that was not picked). Beside the edge it
/// is given back within the run's own walls alone, for past them the wall is not there (rows
/// PF6714, PF6516, PF6587).
#[derive(Debug, Clone)]
struct EndWall {
    /// The region of the face within which the wall's material lies.
    outline: Vec<Segment>,
    /// That region with all the blend can run on over past the edge's end ([`run_on`]); `None`
    /// where the region holds that already.
    past: Option<Vec<Segment>>,
    /// The region the run's walls stand on, carried on over all of `past`, where the run bounds
    /// the opening across the blend ([`Bound::Across`]): past the edge's end no more than that is
    /// given back, for over a corner that draws back from the wall's plane no wall stands (row
    /// PF6593). With it, whether that is the column's own run, whole.
    run: Option<(Region2, bool)>,
    /// The wall's plane where it leans, as [`Leaning::walls`]; `None` too for an earlier round at the
    /// edge's end, which is one of `rounds` (issue 3880). With it, where the run
    /// bounds the opening ([`Bound::Across`]) and its walls are their half-spaces' common part, the
    /// planes of the others that do.
    plane: Option<(Point3, Vec3)>,
    others: Vec<(Point3, Vec3)>,
    /// The earlier rounds on those walls' edges.
    rounds: Vec<Rounded>,
    /// How far past the wall's plane the blend runs on to the run's walls ([`Bound::Across`]);
    /// `None` where that is not established.
    ran: Option<f64>,
    /// Whether the blend ends on the wall's own plane ([`Bound::Around`]): all behind that plane is given
    /// back then, in the edge's own span too, where the wall leans in along the edge (row PF11453).
    on_plane: bool,
    /// Where the pick's own end is cut on the wall's plane whatever stands at its other end, what of the run stands
    /// ahead of that plane (#4657).
    front: Option<fronts::Front>,
    /// The picked edge, its end on the wall, and its unit direction out of it there.
    pick: EdgeId,
    beyond: (Point3, Vec3),
}

/// The regions `a` of one face with `b` by `how`, as outlines of prisms. `None` where they are not made, or one
/// is pinched.
///
/// # Errors
///
/// A spent budget or a stop.
fn on_face(
    a: &[Region],
    b: &Region,
    how: RegionOp,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Region>>, InsertError> {
    let a: Vec<&Region> = a.iter().collect();
    if a.is_empty() {
        return Ok(Some(Vec::new()));
    }
    match scx_planar::boolean(&a, &[b], how, res, budget, stop) {
        // a column whose walls touch along a line is no solid
        Ok(pieces) if pieces.iter().any(|p| !p.region.pinches().is_empty()) => Ok(None),
        Ok(pieces) => Ok(Some(pieces.into_iter().map(|p| p.region).collect())),
        Err(RegionBooleanError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
        Err(RegionBooleanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// A region of the face whose wall is given back, and the one pick it is for (`None`: every pick the
/// column protects).
type GivenBack = (Region, Option<EdgeId>);

impl EndWall {
    /// The wall across the foot `g`, that ends the edge `pick`, its material within the region
    /// `outline`, `past` with what the blend can run on over; `None` where the two share no vertex.
    /// Square to the face, its run given back whole; the caller tells more of it.
    fn new(
        body: &Brep,
        [g, pick]: [EdgeId; 2],
        (outline, past): (Vec<Segment>, Option<Vec<Segment>>),
    ) -> Option<Self> {
        Some(Self {
            outline,
            past,
            run: None,
            plane: None,
            others: Vec::new(),
            rounds: Vec::new(),
            ran: Some(0.0),
            on_plane: false,
            front: None,
            pick,
            beyond: end_on(body, g, pick)?,
        })
    }

    /// The region within which the wall's material past the edge's end is given back.
    fn past_outline(&self) -> &[Segment] {
        self.past.as_ref().unwrap_or(&self.outline)
    }

    /// What is given back of a wall square to the face, as regions of the face, each for every
    /// pick the column protects or for the one that ends here: `within` the run's own walls, and
    /// `past` the edge's end (or the wall's plane, [`EndWall::on_plane`]) what the run's region does not hold (the column gives that back, or
    /// it is cut under another of its walls). Read on the face, for the prisms over these regions
    /// share the foot's side, which their Boolean refuses. `None` where a region is not made.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn regions(
        &self,
        column: &WallColumn,
        [within, past]: [bool; 2],
        cx: &mut Cx<'_>,
    ) -> Result<Option<Vec<GivenBack>>, InsertError> {
        let res = cx.doc.resolution();
        let made = |outer: &[Segment], holes: &[Vec<Segment>]| {
            Region::new(outer.to_vec(), holes.to_vec(), res).ok()
        };
        let Some(run) = made(&column.outer, &column.holes) else {
            return Ok(None);
        };
        let mut budget = cx.budget();
        let mut op = |a: &[Region], b: &Region, how| on_face(a, b, how, res, &mut budget, cx.stop);
        let mut out = Vec::new();
        let mut give = |found: Vec<Region>, own| out.extend(found.into_iter().map(|r| (r, own)));
        if within {
            let Some(wall) = made(&self.outline, &[]) else {
                return Ok(None);
            };
            let Some(found) = op(&[wall], &run, RegionOp::Intersect)? else {
                return Ok(None);
            };
            give(found, None);
        }
        // where the box is as far as the blend can run on, the run's own region, whole, is all
        // there is
        let all = self.past.is_none() && matches!(self.run, Some((_, true)));
        if past && !all {
            let outline = self.past_outline();
            let Some(wall) = made(outline, &[]) else {
                return Ok(None);
            };
            let mut found = vec![wall];
            if !self.on_plane {
                let (from, way) = self.beyond;
                let from = seen(&column.frame, from);
                let way = way_seen(&column.frame, way);
                let Some(way) = way.normalized().map(Vec2::from) else {
                    return Ok(None);
                };
                // the half-plane past the edge's end, as far as the outline reaches and more
                let far = 2.0
                    * outline
                        .iter()
                        .map(|s| (s.start() - from).length())
                        .fold(column.above, f64::max);
                let side = Vec2::new(-way.y, way.x) * far;
                let (a, b) = (from - side, from + side);
                let ahead = [
                    Segment::line(a, a + way * far),
                    Segment::line(a + way * far, b + way * far),
                    Segment::line(b + way * far, b),
                    Segment::line(b, a),
                ];
                let Some(ahead) = made(&ahead, &[]) else {
                    return Ok(None);
                };
                let Some(past) = op(&found, &ahead, RegionOp::Intersect)? else {
                    return Ok(None);
                };
                found = past;
            }
            if let Some(((outer, holes), _)) = &self.run {
                let Some(run) = made(outer, holes) else {
                    return Ok(None);
                };
                let Some(under) = op(&found, &run, RegionOp::Intersect)? else {
                    return Ok(None);
                };
                found = under;
            }
            let Some(found) = op(&found, &run, RegionOp::Subtract)? else {
                return Ok(None);
            };
            give(found, Some(self.pick));
        }
        cx.scratch.note_charged(budget.uncounted());
        Ok(Some(out))
    }

    /// The wall's material within `column`, all of it or `past` the edge's end alone.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn solid(
        &self,
        column: &WallColumn,
        past: bool,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let beyond = (past && !self.on_plane).then_some(self.beyond);
        let others = self.others.iter().copied().filter(|_| past);
        let walls = Leaning {
            walls: self.plane.into_iter().chain(beyond).chain(others).collect(),
            round: Vec::new(),
            rounds: self.rounds.iter().filter(|_| past).cloned().collect(),
            convex: true,
            until: None,
            holds_all: false,
        };
        let outline = if past {
            self.past_outline()
        } else {
            &self.outline
        };
        leaning_solid(column, outline, &walls, cx)
    }
}

/// The prism of `column` above the face over `region`, with its outline.
///
/// # Errors
///
/// A spent budget or a stop.
fn region_above(
    column: &WallColumn,
    region: &Region,
    cx: &mut Cx<'_>,
) -> Result<Option<(Vec<Segment>, Brep)>, InsertError> {
    let outline = region.outer().segments().to_vec();
    let holes = region.holes().iter().map(|h| h.segments().to_vec());
    let span = [-column.above, 0.0];
    let made = prism(&column.frame, outline.clone(), holes.collect(), span, cx)?;
    Ok(made.map(|made| (outline, made)))
}

/// Where the edge `pick` ends on the foot `g`, and its unit direction out of itself there; `None`
/// where the two share no vertex.
fn end_on(body: &Brep, g: EdgeId, pick: EdgeId) -> Option<(Point3, Vec3)> {
    let of_foot = ends(body, g)?;
    let v = ends(body, pick)?
        .into_iter()
        .find(|v| of_foot.contains(v))?;
    Some((body.vertex(v)?.point(), -leaving(body, pick, v)?))
}

/// A wall whose foot a column carries on as the wall's own solid (row PF5612): a cone, over
/// its face's own span along the axis (`span`), its material inside it (towards the axis) or
/// outside it.
#[derive(Debug, Clone, Copy)]
struct Carried {
    cone: scx_surface::Cone,
    inside: bool,
    span: [f64; 2],
}

/// The axis of `cone`: its origin and unit direction of growing height.
fn cone_axis(cone: &scx_surface::Cone) -> (Point3, Vec3) {
    let f = cone.frame();
    (f.origin(), *f.z() * cone.sense().sign())
}

/// Whether the material of a wall on `cone` is inside it, by its outward normal `n` at `p`; `None` where that does
/// not tell.
fn inside_cone(cone: &scx_surface::Cone, (p, n): (Point3, Vec3)) -> Option<bool> {
    let (o, a) = cone_axis(cone);
    let d = p - o;
    let side = n.dot(d - a * d.dot(a));
    (side != 0.0 && side.is_finite()).then_some(side > 0.0)
}

impl Carried {
    /// The cone's axis ([`cone_axis`]).
    fn axis(&self) -> (Point3, Vec3) {
        cone_axis(&self.cone)
    }

    /// The cone's radius at height `h` along [`Carried::axis`]; below zero past the apex.
    fn radius_at(&self, h: f64) -> f64 {
        self.cone.radius().mm() + self.cone.slope() * h
    }

    /// Whether `p` lies strictly inside the wall's solid, by more than `tol`.
    fn holds(&self, p: Point3, tol: f64) -> bool {
        let (o, a) = self.axis();
        let d = p - o;
        let h = d.dot(a);
        if h <= self.span[0] + tol || h >= self.span[1] - tol {
            return false;
        }
        let rho = (d - a * h).length();
        let r = self.radius_at(h);
        if self.inside {
            rho < r - tol
        } else {
            r <= 0.0 || rho > r + tol
        }
    }

    /// Whether the edge `q` may lie in part in the wall's solid, as [`Carried::holds`] reads a
    /// point: `false` only where enclosures of the whole curve prove it does not, or it runs on
    /// a face of a cone that nowhere departs from the wall's by more than `tol` ([`departs`]:
    /// the wall's own face, or another piece of its cone), so along the solid's side.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn may_hold(
        &self,
        body: &Brep,
        q: EdgeId,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let along_side = faces_of(body, q).into_iter().any(|f| {
            matches!(body.face(f).map(scx_brep::Face::surface), Some(Surface::Cone(cone))
                if one_cone(self, &Self { cone: *cone, ..*self }, tol))
        });
        if along_side {
            return Ok(false);
        }
        let (o, a) = self.axis();
        let Some(frame) = frame_square_to(o, a) else {
            return Ok(true);
        };
        let Some(edge) = Framed::new(body, q, &frame) else {
            return Ok(true);
        };
        let back = frame.to_affine();
        let found = edge.least(tol, budget, stop, |edge, at, piece| {
            let h = piece.spans[2];
            if h[1] <= self.span[0] + tol || h[0] >= self.span[1] - tol {
                return Found::Clear;
            }
            // the distances from the axis, by the spans along and across the middle's direction
            let m = Vec3::new(piece.mid.x, piece.mid.y, 0.0);
            let rho = m.length();
            let (e, t) = if rho > 0.0 {
                (m * (1.0 / rho), Vec3::new(-m.y, m.x, 0.0) * (1.0 / rho))
            } else {
                (Vec3::X, Vec3::Y)
            };
            let (e, t) = (edge.along(at, e), edge.along(at, t));
            let far = |s: [f64; 2]| s[0].abs().max(s[1].abs());
            let (near, far) = (e[0].max(0.0), scx_num::fmath::hypot(far(e), far(t)));
            let (r0, r1) = (self.radius_at(h[0]), self.radius_at(h[1]));
            let clear = if self.inside {
                near >= r0.max(r1) - tol
            } else {
                r0.min(r1) > 0.0 && far <= r0.min(r1) + tol
            };
            if clear {
                Found::Clear
            } else if self.holds(back.apply(piece.mid), tol) {
                Found::At(0.0)
            } else {
                Found::Above(0.0)
            }
        })?;
        Ok(found.is_some())
    }
}

/// The span of edge `e` along the unit direction `a` from `o`: read at [`SAMPLES`] spans,
/// the least and the greatest reading each refined by a golden-section search between its
/// neighbouring readings (the extremum taken as the only one there; 30 steps narrow the
/// bracket to a millionth of a span), taken only where it lies more than `tol` past the
/// reading.
fn edge_span(body: &Brep, e: EdgeId, o: Point3, a: Vec3, tol: f64) -> Option<[f64; 2]> {
    let n = SAMPLES;
    let at = |t: f64| edge_point(body, e, t).map(|p| (p - o).dot(a));
    let mut h = Vec::with_capacity(n as usize + 1);
    for i in 0..=n {
        h.push(at(f64::from(i) / f64::from(n))?);
    }
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for (side, sign) in [(0_usize, -1.0), (1, 1.0)] {
        // the reading farthest along `sign`
        let (i, best) = h
            .iter()
            .enumerate()
            .fold((0, f64::NEG_INFINITY), |b, (i, &v)| {
                if sign * v > b.1 { (i, sign * v) } else { b }
            });
        let step = 1.0 / f64::from(n);
        let t = f64::from(u32::try_from(i).ok()?) * step;
        let (mut l, mut r) = ((t - step).max(0.0), (t + step).min(1.0));
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut found = best;
        // golden-section: the bracket shrinks by g each step, to a millionth of a span
        for _ in 0..30 {
            let (m1, m2) = (r - g * (r - l), l + g * (r - l));
            let (v1, v2) = (sign * at(m1)?, sign * at(m2)?);
            found = found.max(v1).max(v2);
            if v1 > v2 {
                r = m2;
            } else {
                l = m1;
            }
        }
        if let Some(slot) = out.get_mut(side) {
            *slot = sign * if found > best + tol { found } else { best };
        }
    }
    Some(out)
}

/// The wall face `w` across the foot `foot` carried on as its own solid ([`Carried`]): a
/// cone whose material side is read at the foot's middle (its outward normal there leaving
/// the axis: the material inside it), over its face's span along the axis (each edge of its
/// loops' readings, refined between them, [`edge_span`], t2's 1218zzCP). `None` for any other
/// face.
fn carried_wall(body: &Brep, w: FaceId, foot: EdgeId, tol: f64) -> Option<Carried> {
    let Surface::Cone(cone) = body.face(w)?.surface() else {
        return None;
    };
    let p = edge_point(body, foot, 0.5)?;
    let uv = cone.invert(p, None).foot().at;
    let n = scx_bodyq::outward_normal(body, w, uv).ok()??;
    let mut c = Carried {
        cone: *cone,
        inside: inside_cone(cone, (p, n))?,
        span: [f64::INFINITY, f64::NEG_INFINITY],
    };
    let (o, a) = c.axis();
    let face = body.face(w)?;
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let edge = u.edge();
        // each edge over its readings' span, each end refined to the extremum between its
        // neighbouring readings where that lies more than `tol` past them (t2's 1218zzCP: a
        // reading alone can miss it on a cut rim). Neither box of the edge, nor a rim's
        // height computed apart from its readings: a frustum ending past (or a hair off) the
        // face's own rim carries the wall on past it, or leaves a sliver the joins refuse
        let [lo, hi] = edge_span(body, edge.id(), o, a, tol)?;
        c.span = [c.span[0].min(lo), c.span[1].max(hi)];
    }
    (c.span[1] > c.span[0]).then_some(c)
}

/// The lowest of the edges `picks` over the region `over` of `frame`'s plane
/// ([`lowest_over`]); `None` where each is proved not to stand over it.
///
/// # Errors
///
/// A spent budget or a stop.
fn lowest_pick<'a>(
    body: &Brep,
    mut picks: impl Iterator<Item = &'a EdgeId>,
    frame: &Frame,
    over: Over<'_>,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut budget = cx.budget();
    let lowest = picks.try_fold(None, |lowest: Option<f64>, &q| {
        let found = lowest_over(body, q, frame, over, tolerance, &mut budget, cx.stop)?;
        Ok(match (lowest, found) {
            (Some(l), Some(h)) => Some(l.min(h)),
            (l, h) => l.or(h),
        })
    });
    // what a stopped or spent search read is charged too
    cx.scratch.note_charged(budget.uncounted());
    lowest
}

/// Whether all of each edge of `run` is farther than `off` from all of each picked edge `on_face`.
/// `true` only where that is proved ([`proved_far`]): a run that is not proved so may be near, so
/// its wall is kept (as a pick near a wall that cannot be proved clear, row PF6516). The ends and the
/// middle of each edge are read first, for a run that is near there needs no search.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn far_run(
    body: &Brep,
    run: &[EdgeId],
    on_face: &[EdgeId],
    off: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    for &g in run {
        for p in [0.0, 0.5, 1.0]
            .into_iter()
            .filter_map(|s| edge_point(body, g, s))
        {
            if nearest(body, on_face, p, cx)?.least <= off {
                return Ok(false);
            }
        }
    }
    let mut budget = cx.budget();
    let far = proved_far(body, run, on_face, off, &mut budget, cx);
    // what a stopped or spent search read is charged too
    cx.scratch.note_charged(budget.uncounted());
    far
}

/// The least distance from the edges `run` to the picked edges `on_face`, to within `fine`: the
/// least reading at [`SAMPLES`] spans of each, and where the run is not proved to come no nearer
/// ([`proved_far`]), the largest distance that is proved, found by halving. A run of which nothing
/// is read is not near.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn near_run(
    body: &Brep,
    run: &[EdgeId],
    on_face: &[EdgeId],
    fine: f64,
    cx: &mut Cx<'_>,
) -> Result<f64, InsertError> {
    let mut near = f64::INFINITY;
    for &g in run {
        for i in 0..=SAMPLES {
            let Some(p) = edge_point(body, g, f64::from(i) / f64::from(SAMPLES)) else {
                continue;
            };
            near = near.min(nearest(body, on_face, p, cx)?.least);
        }
    }
    if !near.is_finite() {
        return Ok(near);
    }
    let mut budget = cx.budget();
    let least = largest(near, fine, |off| {
        proved_far(body, run, on_face, off, &mut budget, cx)
    });
    cx.scratch.note_charged(budget.uncounted());
    least
}

/// The largest distance up to `read` that `holds`, to within `fine`: `read` itself where the one
/// `fine` less does, 0 where none does.
///
/// # Errors
///
/// `holds`'s.
fn largest(
    read: f64,
    fine: f64,
    mut holds: impl FnMut(f64) -> Result<bool, InsertError>,
) -> Result<f64, InsertError> {
    if read <= fine || holds(read - fine)? {
        return Ok(read);
    }
    let (mut lo, mut hi) = (0.0, read - fine);
    while hi - lo > fine {
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            break;
        }
        if holds(mid)? {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(lo)
}

/// The axis-aligned rectangle in `frame` around the readings of `edges`, grown by `grow`:
/// `[low x, low y, high x, high y]`.
fn rect_of(body: &Brep, edges: &[EdgeId], frame: &Frame, grow: f64) -> Option<[f64; 4]> {
    let mut r = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for &g in edges {
        for i in 0..=SAMPLES {
            let q = seen(
                frame,
                edge_point(body, g, f64::from(i) / f64::from(SAMPLES))?,
            );
            r = [r[0].min(q.x), r[1].min(q.y), r[2].max(q.x), r[3].max(q.y)];
        }
    }
    let r = [r[0] - grow, r[1] - grow, r[2] + grow, r[3] + grow];
    r.iter().all(|t| t.is_finite()).then_some(r)
}

/// A wall's foot the band of a pick was judged to reach under [`WallFoot::Stop`] (row PF5612,
/// t2's 1218zzAE (2)), carried from the judgement to the construction choice: the original
/// pick, the face it rolls on (the reached side) and the foot (the edge of that face the band
/// holds; its whole run is the contact's span, the column's box holds it). The construction
/// is chosen for this contact; where no column is built on it, the contact has no
/// construction and the judgement's refusal stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Reached {
    pub(crate) pick: EdgeId,
    pub(crate) side: FaceId,
    pub(crate) foot: EdgeId,
}

/// How face `w` stands on a face of outward normal `up`, where it is ruled along `up`: a plane
/// holding `up` or a cylinder about an axis along `up`, read exactly (the pin's `wall_of` on
/// `exact_ruling`). `None` otherwise. A NURBS net read as an extrusion ([`net_is_extrusion`])
/// is geometry promotion (PF6194): not read where `promotes` is false.
fn wall_of(body: &Brep, w: FaceId, up: Vec3, promotes: bool) -> Option<Wall> {
    let surface = body.face(w)?.surface();
    match Ruling::of(surface) {
        Some(r @ Ruling::Plane { .. }) => r.holds(up).then_some(Wall::Plane),
        Some(r @ Ruling::Axis { origin, .. }) => r.holds(up).then_some(Wall::Cylinder { origin }),
        None => match surface {
            Surface::Nurbs(n)
                if promotes && net_is_extrusion(n, up, body.resolution().zone().mm()) =>
            {
                Some(Wall::Extrusion)
            }
            _ => None,
        },
    }
}

/// The positive finite `w` as `m 2^e` with `m` in `[1, 2)`, exactly; `None` for any other number.
fn mantissa_and_exponent(w: f64) -> Option<(f64, i64)> {
    const BITS: u32 = f64::MANTISSA_DIGITS - 1;
    const BIAS: i64 = 1023;
    if !(w.is_finite() && w > 0.0) {
        return None;
    }
    // (a subnormal number is a normal one by 2^54, exactly)
    let (w, by) = if w.is_normal() {
        (w, 0)
    } else {
        (w * f64::from_bits(((BIAS as u64) + 54) << BITS), 54)
    };
    let bits = w.to_bits();
    let e = i64::try_from(bits >> BITS).ok()? - BIAS - by;
    let m = f64::from_bits((bits & ((1 << BITS) - 1)) | ((BIAS as u64) << BITS));
    Some((m, e))
}

/// The quotient `b / a` of two positive weights as `q 2^e`, `q` in `(1/2, 2)` by one rounding, with no
/// number formed that is too large or too small to hold its digits.
fn weights_ratio(a: f64, b: f64) -> Option<(f64, i64)> {
    let ((a, i), (b, j)) = (mantissa_and_exponent(a)?, mantissa_and_exponent(b)?);
    Some((b / a, j - i))
}

/// How far the quotient `x` of [`weights_ratio`] is from `y`, as a part of `y`: infinite where they are
/// more than a few times apart.
fn ratios_apart(x: (f64, i64), y: (f64, i64)) -> f64 {
    // (`x.0 / y.0` is in (1/4, 4), so equal quotients are at most two powers of two apart here)
    let by = match x.1 - y.1 {
        -2 => 0.25,
        -1 => 0.5,
        0 => 1.0,
        1 => 2.0,
        2 => 4.0,
        _ => return f64::INFINITY,
    };
    (x.0 / y.0 * by - 1.0).abs()
}

/// Whether the NURBS surface `s` is an extrusion along the unit `up`, read from its net (the
/// pin's `net_is_extrusion`): in one direction it is of degree 1 with two rows of points, each
/// point of the second row the matching point of the first moved by one vector along `up` (to
/// the rounding of the points, relative to the net's size), and the weights of the two rows in
/// one ratio, whatever their size and that of the ratio ([`weights_ratio`]; the pin compares their
/// difference with a length, so a leaning wall of small weights passes there). Every ruling of the
/// surface is then that vector's line.
///
/// What the net is off by is held to `zone` over the whole of it. Each point of the second row is
/// some way beside the line along `up` through its point of the first, and a mean of them no
/// further than the furthest: an upper bound of that, every rounding of it counted. With weights
/// off the one ratio by a part `e` of it, a point of the second row's curve is a mean of its points by
/// weights up to that part off the first's, so it is at most `2 e / (1 - e)` of the points' reach
/// further off. `e` is the part read and the roundings of reading it. Both roundings count where the
/// net is very large, and a net they leave uncertain is declined. Anything else is no extrusion.
fn net_is_extrusion(s: &NurbsSurface<3>, up: Vec3, zone: f64) -> bool {
    // 16 roundings of what is compared, the pin's
    const ROUNDINGS: f64 = 16.0 * 1e-12;
    // three quotients of half a unit each and a difference, doubled
    const READING: f64 = 4.0 * f64::EPSILON;
    let net = s.points();
    let weight = |i: usize, j: usize| {
        s.weights()
            .and_then(|w| w.get(i, j).copied())
            .unwrap_or(1.0)
    };
    // the pairs of points across the degree-1 direction
    let pairs: Vec<((usize, usize), (usize, usize))> =
        if s.degree(ParamAxis::U) == 1 && net.nrows() == 2 {
            (0..net.ncols()).map(|j| ((0, j), (1, j))).collect()
        } else if s.degree(ParamAxis::V) == 1 && net.ncols() == 2 {
            (0..net.nrows()).map(|i| ((i, 0), (i, 1))).collect()
        } else {
            return false;
        };
    // the difference of two points, enclosed, and no less than the length of such a one
    let between = |a: Vec3, b: Vec3| {
        let of = Ivl::difference;
        Vec3::new(of(b.x, a.x), of(b.y, a.y), of(b.z, a.z))
    };
    let longest = |v: Vec3<Ivl>| norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()]);
    let along = up.map(Ivl::from);
    let (mut size, mut first) = (1.0_f64, None);
    let (mut reach, mut beside) = (0.0_f64, 0.0_f64);
    let (mut moved_off, mut ratio_off) = (0.0_f64, 0.0_f64);
    for ((i0, j0), (i1, j1)) in pairs {
        let (Some(a), Some(b)) = (net.get(i0, j0), net.get(i1, j1)) else {
            return false;
        };
        let (a, b) = (Vec3::new(a[0], a[1], a[2]), Vec3::new(b[0], b[1], b[2]));
        let Some(ratio) = weights_ratio(weight(i0, j0), weight(i1, j1)) else {
            return false;
        };
        let d = b - a;
        let (a0, d0, ratio0) = *first.get_or_insert((a, d, ratio));
        size = size.max(a.length()).max(b.length());
        reach = reach.max(longest(between(a0, a)));
        beside = beside.max(longest(between(a, b).cross(along)));
        moved_off = moved_off.max((d - d0).length());
        ratio_off = ratio_off.max(ratios_apart(ratio, ratio0));
    }
    let Some((_, d, _)) = first else {
        return false;
    };
    let (len, tol) = (d.length(), ROUNDINGS * size);
    // (written so that what is not a number is declined)
    if !(ratio_off <= ROUNDINGS && moved_off <= tol && len > tol) {
        return false;
    }
    if d.cross(up).length() > (SQUARE * len).max(tol) {
        return false;
    }
    // (by the length `up` really has: it is 1 only to its rounding)
    let beside = Ivl::from(beside) / along.dot(along).sqrt();
    let e = Ivl::from(ratio_off + READING);
    let off = beside + Ivl::from(2.0) * e / (Ivl::from(1.0) - e) * Ivl::from(reach);
    off.hi <= zone
}

/// The point of edge `e` at the fraction `s` of its interval.
fn edge_point(body: &Brep, e: EdgeId, s: f64) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some(curve.point(interval.evaluate(s)))
}

/// Whether the face between edges `a` and `b` closes to a point at their shared vertex: their
/// directions leaving it make an acute angle (row PF5420).
///
/// A resolution choice, no bound on rounding: the shorter edge's chord, laid along its direction
/// at the vertex, must reach along the other's direction by more than the body's zone. Where it
/// reaches less, no end of a straight edge is resolved off the square, and the angle is a right
/// one (one written in a turned part differs from it by its last bits, row PF6714). On a curved
/// edge it reads the tangent at the vertex alone.
fn closes_to_point(body: &Brep, a: EdgeId, b: EdgeId) -> bool {
    let (Some([a0, a1]), Some(eb)) = (ends(body, a), ends(body, b)) else {
        return false;
    };
    let v = if eb.contains(&a0) {
        a0
    } else if eb.contains(&a1) {
        a1
    } else {
        return false;
    };
    match (leaving(body, a, v), leaving(body, b, v)) {
        (Some(da), Some(db)) => {
            let across = |[p, q]: [VertexId; 2]| {
                let (p, q) = (body.vertex(p), body.vertex(q));
                p.zip(q).map_or(0.0, |(p, q)| p.point().distance(q.point()))
            };
            let short = across([a0, a1]).min(across(eb));
            da.dot(db) * short > body.resolution().zone().mm()
        }
        _ => false,
    }
}

/// The unit tangent of edge `e` at its vertex `v`, pointing along the edge away from `v`.
pub(crate) fn leaving(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let at = body.vertex(v)?.point();
    let (t0, t1) = (interval.evaluate(0.0), interval.evaluate(1.0));
    let (t, approach, inward) =
        if (curve.point(t0) - at).length() <= (curve.point(t1) - at).length() {
            (t0, Approach::Above, t1 > t0)
        } else {
            (t1, Approach::Below, t0 > t1)
        };
    let d = curve.tangent_dir(t, approach)?.as_vec();
    Some(if inward { d } else { d * -1.0 })
}

/// The edge's start and end vertices.
fn ends(body: &Brep, e: EdgeId) -> Option<[VertexId; 2]> {
    body.edge(e).map(scx_brep::Edge::ends)
}

/// The interval of the edge's curve it runs over.
fn interval_of(body: &Brep, e: EdgeId) -> Option<Extent1d> {
    let EdgeShape::Curve { interval, .. } = body.edge(e)?.shape() else {
        return None;
    };
    Some(*interval)
}

/// The piece of the loop along edge `e`, over the part `over` of its interval (run from its end to
/// its start where `reversed`) on a
/// wall of kind `wall`, seen in `frame` (the pin's `piece`): a line, or the arc about the
/// cylinder's axis through the edge's middle (the whole circle for a closed edge).
fn piece(
    body: &Brep,
    (e, over): (EdgeId, Extent1d),
    reversed: bool,
    wall: Wall,
    frame: &Frame,
) -> Option<Vec<Segment>> {
    let (s, t) = if reversed { (1.0, 0.0) } else { (0.0, 1.0) };
    let EdgeShape::Curve { curve, .. } = body.edge(e)?.shape() else {
        return None;
    };
    let on = |s: f64| seen(frame, curve.point(over.evaluate(s)));
    let (a, z) = (on(s), on(t));
    match wall {
        Wall::Plane => Some(vec![Segment::line(a, z)]),
        // a straight foot is a line however its wall is kept; a round wall's net (row PF7037) has
        // for its foot a circle in the face's plane, an arc as a cylinder's is
        Wall::Extrusion => match body.edge(e)?.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => Some(vec![Segment::line(a, z)]),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                let origin = c.frame().origin();
                piece(body, (e, over), reversed, Wall::Cylinder { origin }, frame)
            }
            _ => nurbs_of(body, (e, over), reversed, frame),
        },
        Wall::Cylinder { origin } => {
            // the axis is along the frame's z (the wall holds it): its points seen are one,
            // the centre
            let centre = seen(frame, origin);
            let [v0, v1] = ends(body, e)?;
            if v0 == v1 {
                // a loop of its own: the region takes its sense as it is
                let radius = a.distance(centre);
                return Segment::circle_seamed_at(centre, radius, a, Sense::Forward)
                    .map(|c| vec![c]);
            }
            let mid = on(0.5);
            // counter-clockwise where the middle lies on the way from a to z that way
            let angle = |p: Point2| (p - centre).angle();
            let ccw = |from: f64, to: f64| (to - from).rem_euclid(core::f64::consts::TAU);
            let (a0, am, a1) = (angle(a), angle(mid), angle(z));
            let sense = if ccw(a0, am) <= ccw(a0, a1) {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Some(vec![Segment::arc(centre, a, z, sense)])
        }
    }
}

/// The NURBS curve of edge `e` over the part `interval` of its own, seen in `frame` (the foot of a surface of
/// extrusion lies in the face's plane, so its control points seen with their weights are the
/// curve seen), run backwards where `reversed`, as the segments of its spans
/// ([`scx_planar::nurbs_segments`]; the pin's `nurbs_of`). `None` for an edge that is not a
/// NURBS curve, or a curve no segments hold.
fn nurbs_of(
    body: &Brep,
    (e, interval): (EdgeId, Extent1d),
    reversed: bool,
    frame: &Frame,
) -> Option<Vec<Segment>> {
    let EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = body.edge(e)?.shape()
    else {
        return None;
    };
    let domain = c.domain();
    let whole = interval.min() <= domain.min() && interval.max() >= domain.max();
    let trimmed = if whole {
        (**c).clone()
    } else {
        c.trimmed(interval).ok()?
    };
    let points: Vec<[f64; 2]> = trimmed
        .points()
        .iter()
        .map(|p| {
            let q = seen(frame, Point3::new(p[0], p[1], p[2]));
            [q.x, q.y]
        })
        .collect();
    let degree = trimmed.knots().len().checked_sub(points.len() + 1)?;
    let knots = KnotVector::new(degree, trimmed.knots().to_vec()).ok()?;
    let flat = NurbsCurve::<2>::new(knots, points, trimmed.weights().map(<[f64]>::to_vec)).ok()?;
    let flat = if reversed { flat.reversed() } else { flat };
    nurbs_segments(&flat).ok()
}

/// A run of wall feet on a face: each edge, with whether the face's loop runs it from its end
/// to its start, in the order the face's loops run them (the face on their left seen from the
/// side its plane's own normal points to); `closed` where the run comes back to its start.
#[derive(Debug, Clone)]
struct Chain {
    edges: Vec<(EdgeId, bool)>,
    closed: bool,
}

/// The vertices a use of edge `e` runs from and to, against the edge where `reversed`.
fn use_ends(body: &Brep, e: EdgeId, reversed: bool) -> Option<[VertexId; 2]> {
    let [s, t] = ends(body, e)?;
    Some(if reversed { [t, s] } else { [s, t] })
}

/// The runs the feet `feet` (each with the sense its face's loop runs it) make, joined end to
/// start at their vertices as the face's loops run them (the pin's `loops`, which takes only
/// closed loops and joins edges either way; here a run left open, a wall whose foot runs off
/// the face, is kept, and the loops' sense tells the wall's side). `None` where a vertex
/// starts or ends two of them (more than one way on).
fn chains(body: &Brep, feet: &[(EdgeId, bool)]) -> Option<Vec<Chain>> {
    let mut runs = Vec::with_capacity(feet.len());
    for &(e, reversed) in feet {
        runs.push(use_ends(body, e, reversed)?);
    }
    let after = |at: VertexId| -> Option<Option<usize>> {
        let mut found = None;
        for (i, run) in runs.iter().enumerate() {
            if run.first() == Some(&at) {
                if found.is_some() {
                    return None;
                }
                found = Some(i);
            }
        }
        Some(found)
    };
    let mut before = vec![false; feet.len()];
    for run in &runs {
        let [_, end] = *run;
        if let Some(i) = after(end)? {
            *before.get_mut(i)? = true;
        }
    }
    let mut used = vec![false; feet.len()];
    let mut out = Vec::new();
    // open runs first, from the feet nothing runs into; then the closed ones
    let starts: Vec<usize> = (0..feet.len())
        .filter(|&i| !before.get(i).copied().unwrap_or(true))
        .chain(0..feet.len())
        .collect();
    for start in starts {
        if *used.get(start)? {
            continue;
        }
        let [first, _] = *runs.get(start)?;
        let mut edges = Vec::new();
        let mut i = start;
        let closed = loop {
            *used.get_mut(i)? = true;
            edges.push(*feet.get(i)?);
            let [_, end] = *runs.get(i)?;
            if end == first {
                break true;
            }
            match after(end)? {
                Some(next) if !*used.get(next)? => i = next,
                Some(_) => return None,
                None => break false,
            }
        };
        out.push(Chain { edges, closed });
    }
    Some(out)
}

/// The signed area, positive counter-clockwise, of the polygon through the points of the
/// closed run `chain` seen in `frame` at [`SAMPLES`] steps along each edge.
fn turning(body: &Brep, chain: &[(EdgeId, bool)], frame: &Frame) -> Option<f64> {
    let mut ring: Vec<Point2> = Vec::new();
    for &(g, reversed) in chain {
        for i in 0..SAMPLES {
            let t = f64::from(i) / f64::from(SAMPLES);
            ring.push(seen(
                frame,
                edge_point(body, g, if reversed { 1.0 - t } else { t })?,
            ));
        }
    }
    let area: f64 = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(a, b)| a.x * b.y - b.x * a.y)
        .sum();
    Some(area / 2.0)
}

/// Whether a picked edge runs on face `w` within reach of its foot `foot` (a wall blended
/// itself there, a pocket's next side whose rim is picked too): a point of the foot within
/// two sizes (a pick's band and a size to spare) of such a pick, or one not proved farther
/// ([`within`]). A pick on the wall far from the foot (a riser's top edge over a step, t2's
/// 1218zzCB) leaves it a wall. A foot or a pick that cannot be read is within reach: the wall
/// is not given back over it.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn blended(
    body: &Brep,
    w: FaceId,
    foot: EdgeId,
    picked: &[EdgeId],
    size: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let on: Vec<EdgeId> = picked
        .iter()
        .copied()
        .filter(|&p| faces_of(body, p).contains(&w))
        .collect();
    if on.is_empty() {
        return Ok(false);
    }
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(foot).map(scx_brep::Edge::shape)
    else {
        return Ok(true);
    };
    within(
        curve,
        [interval.min(), interval.max()],
        2.0 * size,
        size / 16.0,
        |p| nearest(body, &on, p, cx),
    )
}

/// Whether a point of `curve` over `over` may lie within `limit` of what `read` measures to:
/// `false` only where every piece is proved farther, by its middle's distance less its reach
/// from there. Halved until a middle is within `limit` or a piece reaches no more than
/// `finest`; such a piece not proved farther, a member not read, and what is left after
/// [`PIECES`] pieces are taken as within it.
///
/// # Errors
///
/// `read`'s.
fn within(
    curve: &Curve,
    over: [f64; 2],
    limit: f64,
    finest: f64,
    mut read: impl FnMut(Point3) -> Result<Near, InsertError>,
) -> Result<bool, InsertError> {
    let mut left = vec![over];
    let mut made = 1;
    while let Some([a, b]) = left.pop() {
        let m = 0.5 * (a + b);
        let p = curve.point(m);
        let near = read(p)?;
        if near.unread || near.least <= limit {
            return Ok(true);
        }
        let held = curve.enclose_tight_over(a, b);
        let reach = [(held.x, p.x), (held.y, p.y), (held.z, p.z)]
            .iter()
            .map(|(i, c)| (i.hi - c).max(c - i.lo))
            .fold(0.0, scx_num::fmath::hypot);
        if near.least - reach > limit {
            continue;
        }
        if reach <= finest || !(a < m && m < b) || made >= PIECES {
            return Ok(true);
        }
        left.push([a, m]);
        left.push([m, b]);
        made += 2;
    }
    Ok(false)
}

/// The use after (or before, `ahead` false) the use of edge `e` in the loop of `face` that holds it: the edge
/// it runs on. The face's loops are walked once ([`opening::Loops`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn beside(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    ahead: bool,
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let mut budget = cx.budget();
    let read = loops.of(body, face, &mut budget, cx.stop);
    let next = read.map(|ring| ring.beside(e).map(|[a, b]| if ahead { b } else { a }));
    cx.scratch.note_charged(budget.uncounted());
    Ok(next?)
}

/// The picks `on` of `face` beside each edge of its loops that stands next to one: for each such edge its picks in
/// the order given. So a run asks for the picks its feet end and not each foot of each pick.
///
/// # Errors
///
/// A spent budget or a stop.
fn picks_beside(
    body: &Brep,
    face: FaceId,
    on: impl IntoIterator<Item = EdgeId>,
    loops: &mut opening::Loops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Vec<EdgeId>>, Halt> {
    let mut found: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for q in on {
        // (paid for by the asking)
        let Some([a, b]) = loops.of(body, face, budget, stop)?.beside(q) else {
            continue;
        };
        found.entry(a).or_default().push(q);
        if a != b {
            found.entry(b).or_default().push(q);
        }
    }
    Ok(found)
}

/// The feet of a run as a set, and those of them that end a pick, each with its place in the run: in the run's
/// order, and at one foot in that of the picks ([`picks_beside`]).
type FeetOfRun = (BTreeSet<EdgeId>, Vec<(usize, [EdgeId; 2])>);

/// [`FeetOfRun`] of the run `feet`.
///
/// # Errors
///
/// A spent budget or a stop.
fn feet_of_run(
    feet: &[EdgeId],
    picks: &BTreeMap<EdgeId, Vec<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FeetOfRun, Halt> {
    let (mut all, mut ends) = (BTreeSet::new(), Vec::new());
    for (i, &g) in feet.iter().enumerate() {
        opening::pay(budget, stop)?;
        all.insert(g);
        for &q in picks.get(&g).into_iter().flatten() {
            opening::pay(budget, stop)?;
            ends.push((i, [g, q]));
        }
    }
    Ok((all, ends))
}

/// Where along the edge of the rectangle `corners` (counter-clockwise from its least corner) the
/// point `p` on it lies, as the length run counter-clockwise from the least corner.
fn round_the_box(corners: &[Point2; 4], p: Point2) -> f64 {
    let [lo, _, hi, _] = *corners;
    let (w, h) = (hi.x - lo.x, hi.y - lo.y);
    // the side it lies on: the one it is nearest
    let sides = [
        ((p.y - lo.y).abs(), p.x - lo.x),
        ((hi.x - p.x).abs(), w + (p.y - lo.y)),
        ((hi.y - p.y).abs(), w + h + (hi.x - p.x)),
        ((p.x - lo.x).abs(), 2.0 * w + h + (hi.y - p.y)),
    ];
    sides
        .iter()
        .fold(
            (f64::INFINITY, 0.0),
            |best, &(d, t)| {
                if d < best.0 { (d, t) } else { best }
            },
        )
        .1
}

/// Where the ray from `p` (inside the rectangle `corners`) along `d` leaves it.
fn leaves(corners: &[Point2; 4], p: Point2, d: Vec2) -> Option<Point2> {
    let [lo, _, hi, _] = *corners;
    let mut t = f64::INFINITY;
    for (o, v, l, h) in [(p.x, d.x, lo.x, hi.x), (p.y, d.y, lo.y, hi.y)] {
        if v > 0.0 {
            t = t.min((h - o) / v);
        } else if v < 0.0 {
            t = t.min((l - o) / v);
        }
    }
    (t.is_finite() && t > 0.0).then(|| p + d * t)
}

/// The region an open run's wall stands on within the rectangle `corners` (counter-clockwise
/// from its least corner) that holds the run: the run's pieces `pieces` (the face on their
/// left, the wall on their right), carried on straight from each end along its tangent to the
/// rectangle's edge, closed round the rectangle's edge on the wall's side. Where the two carried
/// on meet within the rectangle they close it there: a wall that narrows to a point past the run
/// (row PF6593), or the face doing so, the wall all round it (the second value, its hole). `None`
/// where an end has no tangent. `pieces` are the run as it is, for its ends' own tangents carry it
/// on: a piece made one with the next before would turn them, and move the outline by far more than
/// `tol` where it meets the rectangle. What then runs on in one line within `tol`, the carried on
/// parts with it, is one line of the outline ([`straightened`]), which so moves by `tol` at most.
fn beyond_open_run(pieces: &[Segment], corners: &[Point2; 4], tol: f64) -> Option<Region2> {
    let (first, last) = (pieces.first()?, pieces.last()?);
    let (s, e) = (first.start(), last.end());
    let out_of_end = Vec2::from(last.derivative_at(1.0).normalized()?);
    let into_start = Vec2::from(first.derivative_at(0.0).normalized()?);
    let e_out = leaves(corners, e, out_of_end)?;
    let s_out = leaves(corners, s, -into_start)?;
    if let Some(at) = crossing([s, s_out], [e, e_out]) {
        let mut ring = vec![Segment::line(at, e)];
        ring.extend(pieces.iter().rev().map(Segment::reversed));
        ring.push(Segment::line(s, at));
        let ring = straightened(ring.into_iter(), tol);
        let (a, b) = (at - s, e - at);
        if a.x * b.y - a.y * b.x > 0.0 {
            return Some((ring, Vec::new()));
        }
        return Some((outline_of(corners), vec![ring]));
    }
    // counter-clockwise, the wall on the left: in from the rectangle to the run's end, back
    // along the run, out from its start, round the rectangle's edge to where it came in
    let mut ring = vec![Segment::line(e_out, e)];
    ring.extend(pieces.iter().rev().map(Segment::reversed));
    ring.push(Segment::line(s, s_out));
    let [lo, _, hi, _] = *corners;
    let perimeter = 2.0 * ((hi.x - lo.x) + (hi.y - lo.y));
    let from = round_the_box(corners, s_out);
    let to = (round_the_box(corners, e_out) - from).rem_euclid(perimeter);
    let mut turns: Vec<(f64, Point2)> = corners
        .iter()
        .map(|&c| ((round_the_box(corners, c) - from).rem_euclid(perimeter), c))
        .filter(|&(t, _)| t > 0.0 && t < to)
        .collect();
    turns.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut at = s_out;
    for (_, c) in turns {
        ring.push(Segment::line(at, c));
        at = c;
    }
    ring.push(Segment::line(at, e_out));
    Some((straightened(ring.into_iter(), tol), Vec::new()))
}

/// A region of a face: its outline and its holes.
type Region2 = (Vec<Segment>, Vec<Vec<Segment>>);

/// The rectangle of `corners`, corner to corner, as an outline.
fn outline_of(&[c0, c1, c2, c3]: &[Point2; 4]) -> Vec<Segment> {
    vec![
        Segment::line(c0, c1),
        Segment::line(c1, c2),
        Segment::line(c2, c3),
        Segment::line(c3, c0),
    ]
}

/// The run `pieces` with the lines that run on in one line made one, each point left out within
/// `tol` of it. A wall in two faces of one plane (a corner filled along the side's own slope, row
/// PF6593) has a foot in two such lines, and a column with a vertex between them has two sides in
/// one plane, which its Boolean refuses (`ChainCutTwice`).
fn straightened(pieces: impl Iterator<Item = Segment>, tol: f64) -> Vec<Segment> {
    let mut out: Vec<Segment> = Vec::new();
    // the points left out of the line `out` ends with
    let mut dropped: Vec<Point2> = Vec::new();
    for piece in pieces {
        if let (Some(&Segment::Line { start: a, end: b }), &Segment::Line { end: c, .. }) =
            (out.last(), &piece)
            && let Some(way) = (c - a).normalized().map(Vec2::from)
            && dropped.iter().chain([&b]).all(|&q| {
                let (d, along) = (q - a, (q - a).dot(way));
                (d - way * along).length() <= tol && along > 0.0 && along < (c - a).length()
            })
        {
            out.pop();
            out.push(Segment::line(a, c));
            dropped.push(b);
            continue;
        }
        dropped.clear();
        out.push(piece);
    }
    out
}

/// Where the lines from `p` to `q` and from `a` to `b` cross, off the ends they start at.
fn crossing([p, q]: [Point2; 2], [a, b]: [Point2; 2]) -> Option<Point2> {
    let (u, v, w) = (q - p, b - a, a - p);
    let over = u.x * v.y - u.y * v.x;
    let (s, t) = (
        (w.x * v.y - w.y * v.x) / over,
        (w.x * u.y - w.y * u.x) / over,
    );
    (s > 0.0 && s < 1.0 && t > 0.0 && t < 1.0).then(|| p + u * s)
}

/// Whether the blend of the pick `q`, one end of it on a wall's foot, goes on round its other end onto another
/// pick of the same face: that pick stands next to `q` in the face's loop. `beside` holds the picks next to each
/// edge ([`picks_beside`]), so neither a pick elsewhere nor one that only shares the corner's vertex is looked at.
fn goes_round(beside: &BTreeMap<EdgeId, Vec<EdgeId>>, q: EdgeId) -> bool {
    beside.get(&q).is_some_and(|by| by.iter().any(|&p| p != q))
}

/// The line in which a wall `w` turned out past the end of the edge `q`, its foot `g` across that end, stands
/// `deep` under the face of outward normal `up` when carried on into the part; no farther along `q` than that is
/// long, or than the corners `part` of the part's box reach, where they are given: the blend goes on round the
/// far end of `q` and past it ([`goes_round`], row PF13424). At a small angle with the face it is many sizes on
/// from the foot (row PF9160). `None` for a wall that starts at neither end of `q`, or is not carried on under it.
fn carried_under(
    body: &Brep,
    (q, part): (EdgeId, Option<&[Point3; 8]>),
    (g, w): Foot,
    up: Vec3,
    deep: f64,
) -> Option<[Point3; 2]> {
    let (mine, other) = (ends(body, q)?, ends(body, g)?);
    let v = mine.into_iter().find(|v| other.contains(v))?;
    let back = leaving(body, q, v)?;
    let out = scx_bodyq::outward_plane(body, w).ok()?.outward;
    // the way across the foot in the face, and how far the wall goes along it for each unit down
    let flat = out - up * out.dot(up);
    let slope = out.dot(up) / flat.dot(flat);
    let on = flat * (slope * deep);
    if on.dot(back).is_nan() || on.dot(back) <= 0.0 {
        return None;
    }
    let [a, b] = mine.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    let mut long = (b? - a?).length();
    if let Some(part) = part {
        let (from, way) = (body.vertex(v)?.point(), Vec3::from(on.normalized()?));
        let reach = part.iter().map(|&c| (c - from).dot(way));
        long = reach.fold(long, f64::max);
    }
    let on = if on.length() > long {
        on * (long / on.length())
    } else {
        on
    };
    let [a, z] = other.map(|v| body.vertex(v).map(|x| x.point() + on));
    Some([a?, z?])
}

/// The rectangle around `pieces` in their plane (an arc within its circle's box), grown by
/// `grow`, corner to corner (the pin's `box_around`).
fn box_around(pieces: &[Segment], grow: f64) -> Option<[Point2; 4]> {
    let (mut lx, mut ly, mut hx, mut hy) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    let mut take = |p: Point2, r: f64| {
        lx = lx.min(p.x - r);
        hx = hx.max(p.x + r);
        ly = ly.min(p.y - r);
        hy = hy.max(p.y + r);
    };
    for piece in pieces {
        if !spread(piece, &mut take) {
            return None;
        }
    }
    if ![lx, ly, hx, hy].iter().all(|t| t.is_finite()) {
        return None;
    }
    Some([
        Point2::new(lx - grow, ly - grow),
        Point2::new(hx + grow, ly - grow),
        Point2::new(hx + grow, hy + grow),
        Point2::new(lx - grow, hy + grow),
    ])
}

/// A picked edge's end on a wall's foot and its unit direction out of itself there
/// ([`end_on`]); `None` for an edge that is not straight, which may run on anywhere in the part.
type RunOn = Option<(Point3, Vec3)>;

/// How the edge `pick` runs on past its end on the foot `g`; `None` where the two share no vertex.
fn runs_on(body: &Brep, [g, pick]: [EdgeId; 2], tolerance: f64) -> Option<RunOn> {
    let end = end_on(body, g, pick)?;
    let EdgeShape::Curve { curve, interval } = body.edge(pick)?.shape() else {
        return Some(None);
    };
    Some(crate::flat::line_of(curve, *interval, tolerance).map(|_| end))
}

/// How deep a pick's blend is on one face of its edge.
#[derive(Debug, Clone, Copy)]
enum Deep {
    /// Its section's setback there.
    Setback(f64),
    /// It has no section read ([`section_of`]): no deeper than this ([`cut_reach`]).
    Within(f64),
}

impl Deep {
    /// The most it is.
    const fn most(self) -> f64 {
        let (Self::Setback(reach) | Self::Within(reach)) = self;
        reach
    }
}

/// What the feet `run` do past the end of the edge `pick` that the foot `foot` leaves on the plane
/// `face`, for its blend `deep` deep there ([`behind`]). An edge that stands on the wall's top is
/// left with a shelf ([`opening::other_foot`]), and so is one whose other end is open where the run is not
/// read: that it is followed is then not known (`insert`'s `WallBand::follows` asks the same).
/// Where the opening widens behind that end the style asked there decides ([`BlendOptions::style_at`],
/// Brett D193): a blend that stops ends on the end wall's plane, however deep it is. So it does on a wall that
/// leans, wherever it ends.
/// With it, whether that style is why the blend ends on that plane.
/// `None` between two walls, where neither is known, and for a blend that stops where it isn't known
/// whether the front has a plane to stop on.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
fn ends_on(
    body: &Brep,
    ((face, plane), [foot, pick]): ((FaceId, &Plane), [EdgeId; 2]),
    run: &BTreeSet<EdgeId>,
    (deep, size): (Deep, f64),
    (opts, tol): (&BlendOptions, f64),
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Option<(Bound, bool)>, InsertError> {
    let mut budget = cx.budget();
    let concave = |g: EdgeId, budget: &mut Budget| {
        Ok::<_, InsertError>(concave_edge(body, g, size, budget, cx)? == Some(true))
    };
    let reach = deep.most();
    let feet = [foot, pick];
    let paid: (&mut Budget, &Stop) = (&mut budget, cx.stop);
    let run = Some(run);
    let read = behind(
        body,
        (face, plane),
        feet,
        (reach, tol),
        run,
        loops,
        paid,
        concave,
    );
    let read = read.and_then(|read| {
        let square =
            || end_of(body, feet).map(|v| opts.style_at(pick, v)) == Some(EndStyle::Square);
        let mut stopped = false;
        let bound = match read {
            Behind::Shelf => Bound::Around,
            // (a front with no plane of its own is no place to stop: that blend follows)
            Behind::Widens {
                fold: Fold::Sharp, ..
            } if square() => {
                stopped = true;
                Bound::Around
            }
            Behind::Widens {
                fold: Fold::Unread, ..
            } if square() => return Ok(None),
            Behind::Widens {
                feet,
                whole,
                until,
                past,
                ..
            } => Bound::Across {
                feet,
                whole,
                until,
                // (how far past at a depth that is no setback: none is none at a less depth too)
                past: past.filter(|_| matches!(deep, Deep::Setback(_))),
            },
            // nothing widens on the face, but under it a leaning front goes on past where the wall ends
            Behind::Plain { .. } if square() && leans(body, face, foot) => {
                stopped = true;
                Bound::Around
            }
            Behind::Plain {
                feet,
                whole,
                until,
                past,
            } => Bound::Across {
                feet,
                whole,
                until,
                past: Some(past),
            },
            Behind::Unread => {
                let beside = loops.of(body, face, &mut budget, cx.stop)?.beside(pick);
                let between = match beside {
                    Some([a, b]) => concave(a, &mut budget)? && concave(b, &mut budget)?,
                    None => false,
                };
                return Ok((!between).then_some((Bound::Around, false)));
            }
        };
        Ok(Some((bound, stopped)))
    });
    cx.scratch.note_charged(budget.uncounted());
    read
}

/// How far from square to a face a wall's unit normal reads as square to it, by rounding.
const UPRIGHT: f64 = 1e-12;

/// Whether the flat wall across the foot `g` of the flat face `face` leans, in or out.
fn leans(body: &Brep, face: FaceId, g: EdgeId) -> bool {
    let out = |f: FaceId| scx_bodyq::outward_plane(body, f).ok().map(|p| p.outward);
    let wall = body
        .edge(g)
        .and_then(|e| e.fins().map(|f| f.face).find(|&f| f != face));
    let both = out(face).zip(wall.and_then(out));
    both.is_some_and(|(up, n)| n.dot(up).abs() > UPRIGHT)
}

/// Where the plane of the end wall a blend stops on has left the blend, seen in `frame`: from the end of `pick`
/// on the wall's foot `g`, the plane's points at the four corners of all the blend can take there, `reach` in
/// on the face of outward normal `up` and `size` under it. A wall that leans in at a small angle leaves the
/// blend many sizes on, past its own end (a shelf over the edge, row PF11166), and what holds the blend must
/// reach so far; no farther than the part, whose box has the corners `part`. `None` for a wall along the edge,
/// which never leaves it.
fn stop_plane(
    body: &Brep,
    [g, pick]: [EdgeId; 2],
    (reach, size, up): (f64, f64, Vec3),
    part: [Point3; 8],
    frame: &Frame,
) -> Option<Vec<Segment>> {
    let (from, out) = end_on(body, g, pick)?;
    let (_, foot) = end_on(body, pick, g)?;
    let far = part
        .iter()
        .map(|&c| (c - from).length())
        .fold(0.0, f64::max);
    let foot = foot * -1.0;
    let into = Vec3::from((foot - out * foot.dot(out)).normalized()?);
    // the wall's normal: across its foot, and leaning as the wall does
    let n = body.edge(g)?.fins().find_map(|f| {
        let plane = scx_bodyq::outward_plane(body, f.face).ok()?;
        (plane.outward.cross(up).length() > SQUARE).then_some(plane.outward)
    })?;
    let on = n.dot(out);
    if on.is_nan() || on.abs() <= f64::EPSILON {
        return None;
    }
    let at = |y: f64, z: f64| {
        let along = -(n.dot(into) * y - n.dot(up) * z) / on;
        seen(frame, from + out * along.clamp(-far, far) + into * y)
    };
    let corners = [(0.0, 0.0), (reach, 0.0), (reach, size), (0.0, size)].map(|(y, z)| at(y, z));
    let next = corners.iter().cycle().skip(1);
    Some(
        corners
            .iter()
            .zip(next)
            .map(|(&a, &b)| Segment::line(a, b))
            .collect(),
    )
}

/// The box `near` of `frame` (counter-clockwise from its least corner) grown to hold all that a
/// blend can reach where it runs on past the picked edges' ends `ends`: along each edge's own line
/// to past the part, whose box has the corners `part`, `grow` either side of it; the whole part
/// for an edge that is not straight. Row PF6714: a box of a few sizes past the wall's own feet
/// left the edge beyond it blended. Row PF6593: a size either side of the line is too little, for
/// a wall left standing there touches the blend's contact line; all of the part is too much, for
/// it takes in the band of a pick on the part's far side.
fn run_on(
    near: &[Point2; 4],
    part: [Point3; 8],
    ends: &[RunOn],
    grow: f64,
    frame: &Frame,
) -> [Point2; 4] {
    let [lo, _, hi, _] = *near;
    let (mut lx, mut ly, mut hx, mut hy) = (lo.x, lo.y, hi.x, hi.y);
    let mut take = |p: Point3| {
        let p = seen(frame, p);
        (lx, ly) = (lx.min(p.x - grow), ly.min(p.y - grow));
        (hx, hy) = (hx.max(p.x + grow), hy.max(p.y + grow));
    };
    for end in ends {
        if let Some((from, out)) = *end {
            let far = part
                .iter()
                .map(|&c| (c - from).dot(out))
                .fold(0.0, f64::max);
            take(from);
            take(from + out * far);
        } else {
            part.into_iter().for_each(&mut take);
        }
    }
    [
        Point2::new(lx, ly),
        Point2::new(hx, ly),
        Point2::new(hx, hy),
        Point2::new(lx, hy),
    ]
}

/// A wall's foot on the face and the wall standing on it, a plane or a [`RoundWall`].
type Foot = (EdgeId, FaceId);

/// A run's walls carried on through the face, and its feet seen in the face's frame.
type WallsRead = (Leaning, Vec<Segment>);

/// A run of feet, with its walls where they are read already.
type ReadRun = (Vec<Foot>, Option<WallsRead>);

/// The picks on one face, as [`carried_run`] asks of them.
struct PicksOn {
    /// Each, with how deep its blend is on the face.
    deep: Vec<(EdgeId, f64)>,
    /// The vertices they end at.
    ends: BTreeSet<VertexId>,
}

/// The least part of a leaning wall's slope that runs through the face (the pin's `1e-3`): a
/// wall nearer to lying along it is not planned.
const THROUGH: f64 = 1e-3;

/// How far off another wall's plane, of the longer foot, a foot's end lies to be on one of its
/// sides (the pin's `1e-9`, which reads the foot's middle: a foot across the plane has a middle
/// on one side of it).
const ASIDE: f64 = 1e-9;

/// `feet` in runs joined end to end at their vertices, in order (the pin's `runs`).
///
/// # Errors
///
/// A spent budget or a stop: each foot pays for the groups it is held against.
fn runs(
    body: &Brep,
    feet: &[Foot],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Foot>>, Halt> {
    let mut groups: Vec<(Vec<VertexId>, Vec<Foot>)> = Vec::new();
    for &(g, w) in feet {
        let mine = ends(body, g).map_or_else(Vec::new, |e| e.to_vec());
        opening::pay(budget, stop)?;
        let held: usize = groups.iter().map(|(vs, _)| vs.len()).sum();
        budget.charge(held as u64).map_err(Halt::Exhausted)?;
        // the groups sharing an end with this foot are merged into its group
        let (joined, mut kept): (Vec<_>, Vec<_>) = groups
            .into_iter()
            .partition(|(vs, _)| mine.iter().any(|v| vs.contains(v)));
        let mut merged = (mine, vec![(g, w)]);
        for (vs, es) in joined {
            merged.0.extend(vs);
            merged.1.extend(es);
        }
        kept.push(merged);
        groups = kept;
    }
    Ok(groups.into_iter().map(|(_, es)| es).collect())
}

/// A run of flat walls with the earlier rounds on their edges ([`rounded_runs`]).
struct RoundedRun {
    walls: Vec<Foot>,
    rounds: Vec<Rounded>,
}

/// [`runs`] of the flat walls' feet `open` of face `f` (outward normal `up`), those that an earlier
/// round lies between as one, with their rounds. `curved`: the feet of the face's other walls.
///
/// A round is followed from a flat wall it is tangent to, or that cuts it, over the feet that follow
/// it, to the next flat wall. One that cannot be carried on ([`Rounded::read`], [`Rounded::meet`]) leaves its
/// walls as they would meet without it where the blend does not come to that corner
/// ([`corner_beyond`]). Else the feet of its run are given apart, as left out: a wall's own
/// half-space alone would give back what lies past the other. `blend`: how far the picks' blend
/// comes in along the face, and how far under it at most.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn rounded_runs(
    body: &Brep,
    up: Vec3,
    (open, curved): (&[Foot], &[Foot]),
    on_face: &[EdgeId],
    (size, blend, frame): (f64, [f64; 2], &Frame),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Vec<RoundedRun>, Vec<EdgeId>), InsertError> {
    let tol = body.resolution().approx().mm();
    // (a corner that the blend touches and no more is one it does not come to)
    let blend = [blend[0] - tol, blend[1]];
    let split = runs(body, open, budget, cx.stop)?.into_iter();
    let alone = |walls| RoundedRun {
        walls,
        rounds: Vec::new(),
    };
    if curved.is_empty() {
        return Ok((split.map(alone).collect(), Vec::new()));
    }
    // each run with whether all of it can be carried on, and where each flat foot's run stands
    let mut joined: Vec<Option<(RoundedRun, bool)>> =
        split.map(|walls| Some((alone(walls), true))).collect();
    let mut place: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, run) in joined.iter().enumerate() {
        for &(g, _) in run.iter().flat_map(|(run, _)| &run.walls) {
            opening::pay(budget, cx.stop)?;
            place.insert(g, i);
        }
    }
    let on_curved = by_vertex(body, curved, budget, cx.stop)?;
    let on_open = by_vertex(body, open, budget, cx.stop)?;
    let point = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let mut seen_feet: BTreeSet<EdgeId> = BTreeSet::new();
    let (mut kept, mut left_out) = (Vec::new(), Vec::new());
    for &(g, w) in open {
        opening::pay(budget, cx.stop)?;
        let Ok(plane) = scx_bodyq::outward_plane(body, w) else {
            continue;
        };
        let wall = (plane.point, plane.outward * -1.0);
        for v in ends(body, g).into_iter().flatten() {
            let Some(first) = next_foot(&on_curved, v, &seen_feet, budget, cx.stop)? else {
                continue;
            };
            let mut round = Rounded::read(body, first, up, budget, cx)?;
            let mut carried = round.as_mut().zip(point(v)).is_some_and(|(r, p)| {
                r.end_on_wall(wall, tol).is_some() || r.end_at_wall(wall.1, p)
            });
            // any other curved wall, that the flat one neither runs on into nor cuts, ends it
            if !carried && !runs_smoothly_on(body, wall.1, first, v, budget, cx)? {
                continue;
            }
            let (mut at, mut foot) = (v, first);
            let (mut rounds, mut feet) = (Vec::new(), Vec::new());
            loop {
                seen_feet.insert(foot.0);
                feet.push(foot);
                match (round, point(at)) {
                    (Some(r), _) if rounds.is_empty() => rounds.push(r),
                    (Some(r), Some(p)) => carried &= Rounded::meet(&mut rounds, r, p, tol),
                    _ => carried = false,
                }
                let Some(&far) = ends(body, foot.0).iter().flatten().find(|&&x| x != at) else {
                    break;
                };
                at = far;
                let Some(on) = next_foot(&on_curved, at, &seen_feet, budget, cx.stop)? else {
                    break;
                };
                foot = on;
                round = Rounded::read(body, foot, up, budget, cx)?;
            }
            let onto = next_foot(&on_open, at, &BTreeSet::from([g]), budget, cx.stop)?;
            // a wall the last round is not tangent to cuts it
            if let Some((_, x)) = onto
                && carried
                && let Some(last) = rounds.last_mut()
            {
                let far = scx_bodyq::outward_plane(body, x).ok();
                carried = far.zip(point(at)).is_some_and(|(far, p)| {
                    let into = far.outward * -1.0;
                    last.end_on_wall((far.point, into), tol).is_some() || last.end_at_wall(into, p)
                });
            }
            // the runs at both its ends, made one
            let mut slots: Vec<usize> = place.get(&g).copied().into_iter().collect();
            let far = onto.and_then(|(e, _)| place.get(&e).copied());
            slots.extend(far.filter(|i| !slots.contains(i)));
            let mut all: Vec<Foot> = Vec::new();
            for (run, _) in slots.iter().filter_map(|&i| joined.get(i)?.as_ref()) {
                let feet = run.walls.len() as u64;
                budget.charge(feet).map_err(Halt::Exhausted)?;
                all.extend(&run.walls);
            }
            let one = leaning_walls(body, &all, (up, frame, size), (budget, cx.stop))?;
            let convex = one.is_some_and(|(walls, _)| walls.convex);
            // (asked only where the answer counts: one convex piece with its rounds is carried on
            // wherever the blend goes)
            let mut whole = carried && convex;
            if !whole {
                let beyond = match onto {
                    Some(onto) => {
                        let (corner, picks) = ([(g, w), onto], (&*feet, on_face));
                        corner_beyond(body, up, corner, picks, blend, budget, cx)?
                    }
                    None => false,
                };
                // walls that are not all of one convex piece are not planned as one run: past a
                // corner the blend does not come to, each run is what it is by itself
                if beyond && (!convex || slots.len() < 2) {
                    continue;
                }
                if !beyond {
                    left_out.extend(feet.iter().map(|&(e, _)| e));
                }
                rounds.clear();
                whole = beyond;
            }
            let mut one = RoundedRun {
                walls: Vec::new(),
                rounds,
            };
            for i in slots {
                let Some((run, all)) = joined.get_mut(i).and_then(Option::take) else {
                    continue;
                };
                for &(e, _) in &run.walls {
                    opening::pay(budget, cx.stop)?;
                    place.insert(e, joined.len());
                }
                one.walls.extend(run.walls);
                one.rounds.extend(run.rounds);
                whole &= all;
            }
            joined.push(Some((one, whole)));
        }
    }
    for (run, mut whole) in joined.into_iter().flatten() {
        // every wall and round of the run on the material side of each round, all along its foot
        let feet: Vec<EdgeId> = run.feet();
        for r in &run.rounds {
            for &g in &feet {
                if !whole {
                    break;
                }
                whole = r.holds(body, g, 4.0 * tol, budget, cx)?;
            }
        }
        if whole {
            kept.push(run);
        } else {
            left_out.extend(feet);
        }
    }
    Ok((kept, left_out))
}

/// `feet` by the vertices they end at, each paid.
fn by_vertex(
    body: &Brep,
    feet: &[Foot],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Vec<Foot>>, Halt> {
    let mut at: BTreeMap<VertexId, Vec<Foot>> = BTreeMap::new();
    for &foot in feet {
        opening::pay(budget, stop)?;
        for v in ends(body, foot.0).into_iter().flatten() {
            at.entry(v).or_default().push(foot);
        }
    }
    Ok(at)
}

/// The first of the feet `on` the vertex `at` that is not one of `not`, each looked at paid.
fn next_foot(
    on: &BTreeMap<VertexId, Vec<Foot>>,
    at: VertexId,
    not: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, Halt> {
    for &foot in on.get(&at).into_iter().flatten() {
        opening::pay(budget, stop)?;
        if !not.contains(&foot.0) {
            return Ok(Some(foot));
        }
    }
    Ok(None)
}

/// The curve of edge `e`, and the part of it that the edge is; `None` for an edge with no curve.
fn curve_over(body: &Brep, e: EdgeId) -> Option<(&Curve, Extent1d)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

/// Whether the edges `g` and `q` are proved to be at least `off` apart, all along both. `false` proves
/// nothing. Each pair of pieces is paid.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn proved_off(
    body: &Brep,
    [g, q]: [EdgeId; 2],
    off: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    opening::pay(budget, cx.stop)?;
    let (Some((a, over_a)), Some((b, over_b))) = (curve_over(body, g), curve_over(body, q)) else {
        return Ok(false);
    };
    let off = Length::from_mm(off.max(0.0));
    match a.proved_apart_within(over_a, b, over_b, off, budget, cx.stop) {
        Ok(apart) => Ok(apart),
        Err(why) => {
            failed(why, g, cx)?;
            Ok(false)
        }
    }
}

/// Whether each of `feet` is proved to be at least `off` from each of the picks `on_face`
/// ([`proved_off`]).
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn proved_far(
    body: &Brep,
    feet: &[EdgeId],
    on_face: &[EdgeId],
    off: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for &g in feet {
        for &q in on_face {
            if !proved_off(body, [g, q], off, budget, cx)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The least and the most of edge `e`'s box along the unit `n`, seen from `o`; `None` for an edge
/// with no curve.
///
/// # Errors
///
/// A spent budget or a stop.
fn span_along(
    body: &Brep,
    e: EdgeId,
    (o, n): (Point3, Vec3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, Halt> {
    let Some((curve, interval)) = curve_over(body, e) else {
        return Ok(None);
    };
    opening::pay_over(curve, [interval.min(), interval.max()], budget, stop)?;
    let held = curve.enclose_tight_over(interval.min(), interval.max());
    let ends = [(held.x, o.x, n.x), (held.y, o.y, n.y), (held.z, o.z, n.z)]
        .map(|(h, o, n)| [(h.lo - o) * n, (h.hi - o) * n]);
    let least: f64 = ends.iter().map(|[a, b]| a.min(*b)).sum();
    let most: f64 = ends.iter().map(|[a, b]| a.max(*b)).sum();
    Ok(Some([least, most]))
}

/// How far off tangent (a sine, a tenth of a degree) a curved wall leaves a flat one and still is
/// a round of its edge.
const SMOOTH: f64 = 1.75e-3;

/// Whether the flat wall with the unit normal `into` into its material runs on smoothly at `v`
/// into the curved wall of the foot `next`.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn runs_smoothly_on(
    body: &Brep,
    into: Vec3,
    (g, w): Foot,
    v: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    match scx_bodyq::outward_normal_near(body, w, p, budget, cx.stop) {
        Ok(n) => Ok(n.is_some_and(|n| n.dot(into) < 0.0 && n.cross(into).length() <= SMOOTH)),
        Err(why) => {
            failed(why, g, cx)?;
            Ok(false)
        }
    }
}

/// Whether a blend that comes `along` in from the picks `on_face` and at most `under` below the face
/// stays clear of the corner between two flat walls of the face of outward normal `up`, which curved
/// walls with the feet `between` cut off: of those feet and of the point where the two walls would
/// meet, on the face and as far under it as the blend goes. What the walls hold is then their half-spaces' alone.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn corner_beyond(
    body: &Brep,
    up: Vec3,
    [(g, w), (h, x)]: [Foot; 2],
    (between, on_face): (&[Foot], &[EdgeId]),
    [along, under]: [f64; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let out = |f: FaceId| scx_bodyq::outward_plane(body, f).ok().map(|p| p.outward);
    let (Some(m), Some(n), Some(p), Some(q)) = (
        out(w),
        out(x),
        edge_point(body, g, 0.5),
        edge_point(body, h, 0.5),
    ) else {
        return Ok(false);
    };
    let (foot, down) = (m.cross(up), m.cross(n));
    let (across, deep) = (foot.dot(n), down.dot(up));
    if across.abs() < THROUGH || deep.abs() < THROUGH {
        return Ok(false);
    }
    let tip = p + foot * ((q - p).dot(n) / across);
    // how the corner's line moves along the face on its way under it
    let aside = (up - down * (1.0 / deep)) * under;
    let feet: Vec<EdgeId> = between.iter().map(|&(g, _)| g).collect();
    let off = along + aside.length();
    for &q in on_face {
        opening::pay(budget, cx.stop)?;
        let at_tip = match closest_to_point(body, &[], &[q], tip, budget, cx.stop) {
            Ok(near) => near,
            Err(why) => {
                failed(why, q, cx)?;
                None
            }
        };
        // (a pick that is not read may be near)
        let Some(at_tip) = at_tip else {
            return Ok(false);
        };
        if at_tip.distance.mm() > off && proved_far(body, &feet, &[q], off, budget, cx)? {
            continue;
        }
        // or where it moves along the pick and not towards it: seen in the way from the corner to the
        // pick, the pick's box lies past the corner, the feet and both as they are moved
        let Some(n) = (at_tip.point - tip).normalized().map(Vec3::from) else {
            return Ok(false);
        };
        let mut over = 0.0_f64;
        for &g in &feet {
            let Some([_, most]) = span_along(body, g, (tip, n), budget, cx.stop)? else {
                return Ok(false);
            };
            over = over.max(most);
        }
        let over = over + aside.dot(n).max(0.0);
        let span = span_along(body, q, (tip, n), budget, cx.stop)?;
        if !span.is_some_and(|[least, _]| least - over > along) {
            return Ok(false);
        }
    }
    Ok(true)
}

impl RoundedRun {
    /// The feet of its walls, then those of its rounds.
    fn feet(&self) -> Vec<EdgeId> {
        let walls = self.walls.iter().map(|&(g, _)| g);
        walls
            .chain(self.rounds.iter().flat_map(|r| r.feet.iter().copied()))
            .collect()
    }
}

/// The walls of `run` on the face of outward normal `up`, each carried on as itself, along its own
/// plane or about its own axis, and their feet seen in `frame` (the pin's `half_space_column`).
/// `None` where a foot is not straight, a wall lies along the face ([`THROUGH`]), or the feet lie
/// on both sides of the others' walls. Every foot, pole of a foot's net and pair of feet is paid.
///
/// # Errors
///
/// A spent budget or a stop.
fn leaning_walls(
    body: &Brep,
    run: &[Foot],
    (up, frame, size): (Vec3, &Frame, f64),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<WallsRead>, Halt> {
    let tol = body.resolution().approx().mm();
    // each wall: a foot's ends and the unit normal into its material
    let mut walls: Vec<([Point3; 2], Vec3)> = Vec::with_capacity(run.len());
    let mut round: Vec<Option<RoundWall>> = Vec::with_capacity(run.len());
    let mut outline = Vec::with_capacity(run.len());
    for &(g, w) in run {
        opening::pay(budget, stop)?;
        let own = RoundWall::of(body, w, up);
        let out = match own {
            Some(wall) => {
                let into = edge_point(body, g, 0.5).and_then(|p| wall.inward(p));
                into.map(|into| -into)
            }
            None => scx_bodyq::outward_plane(body, w).ok().map(|p| p.outward),
        };
        let Some(out) = out.filter(|out| out.cross(up).length() >= THROUGH) else {
            return Ok(None);
        };
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(g).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let line = curve.line_within_paid(*interval, tol, || opening::pay(budget, stop))?;
        let ends = [0.0, 1.0].map(|s| edge_point(body, g, s));
        let (Some(_), [Some(a), Some(z)]) = (line, ends) else {
            return Ok(None);
        };
        round.push(own);
        outline.push(Segment::line(seen(frame, a), seen(frame, z)));
        walls.push(([a, z], -out));
    }
    let (mut inside, mut outside) = (false, false);
    for (i, (&([a, z], into), wall)) in walls.iter().zip(&round).enumerate() {
        for (j, &([b0, b1], _)) in walls.iter().enumerate() {
            if i == j {
                continue;
            }
            opening::pay(budget, stop)?;
            let scale = (z - a).length().max((b1 - b0).length()).max(size);
            for b in [b0, b1] {
                let side = wall
                    .as_ref()
                    .map_or_else(|| (b - a).dot(into), |wall| wall.depth(b));
                inside |= side > ASIDE * scale;
                outside |= side < -ASIDE * scale;
            }
        }
    }
    if inside && outside {
        return Ok(None);
    }
    let round = round.into_iter().enumerate();
    let round = round.filter_map(|(i, wall)| Some((i, wall?))).collect();
    let walls = walls.into_iter().map(|([a, _], into)| (a, into)).collect();
    Ok(Some((
        Leaning {
            walls,
            round,
            rounds: Vec::new(),
            convex: !outside,
            until: None,
            holds_all: false,
        },
        outline,
    )))
}

/// `run`, whose walls stand on a flat face of outward normal `up`, as it is carried on through it (row
/// PF12540): `picks` are those on that face.
///
/// A run with no round wall is itself. With one, a wall that no blend comes near, and that every other
/// foot lies outside of, only adds to the others' material (the floor a hub stands on): it is left out,
/// so that the rest is one solid's. Where the feet still lie on both sides of the walls, or a foot ends
/// a pick, the round walls are not read, as before that row, and what stays is the runs of planes.
///
/// Every foot and every pair of feet looked at is paid, those that settle nothing too.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn carried_run(
    body: &Brep,
    run: Vec<Foot>,
    on @ (up, _, size): (Vec3, &Frame, f64),
    picks: &PicksOn,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<ReadRun>, InsertError> {
    // each foot, whether its wall is round, a flat wall's normal, and the foot's ends
    let mut read = Vec::with_capacity(run.len());
    let (mut any_round, mut touched) = (false, false);
    for &(g, w) in &run {
        opening::pay(budget, cx.stop)?;
        let round = RoundWall::of(body, w, up).is_some();
        let out = scx_bodyq::outward_plane(body, w).ok().map(|p| p.outward);
        let at = [0.0, 1.0].map(|s| edge_point(body, g, s));
        any_round |= round;
        touched |= ends(body, g).is_some_and(|vs| vs.iter().any(|v| picks.ends.contains(v)));
        read.push(((g, w), round, out, at));
    }
    if !any_round {
        return Ok(vec![(run, None)]);
    }
    if !touched {
        let mut kept = Vec::with_capacity(run.len());
        let mut kept_round = false;
        for (i, &(foot @ (g, _), round, out, [from, _])) in read.iter().enumerate() {
            // (the pairs first: a wall some foot lies behind is kept however far the blends are)
            let mut adds = true;
            for (j, &(_, _, _, at)) in read.iter().enumerate() {
                if i == j {
                    continue;
                }
                opening::pay(budget, cx.stop)?;
                adds = match (out, from, at) {
                    (Some(out), Some(from), [Some(a), Some(z)]) => {
                        [a, z].iter().all(|p| (*p - from).dot(out) > -ASIDE * size)
                    }
                    _ => false,
                };
                if !adds {
                    break;
                }
            }
            let mut near = !adds;
            for &(q, deep) in &picks.deep {
                if near {
                    break;
                }
                opening::pay(budget, cx.stop)?;
                near = !far_run(body, &[g], &[q], deep.max(size), cx)?;
            }
            if near {
                kept.push(foot);
                kept_round |= round;
            }
        }
        if kept_round && let Some(walls) = leaning_walls(body, &kept, on, (budget, cx.stop))? {
            return Ok(vec![(kept, Some(walls))]);
        }
    }
    let flat = read.iter().filter(|(_, round, ..)| !round);
    let flat: Vec<Foot> = flat.map(|&(foot, ..)| foot).collect();
    let flat = runs(body, &flat, budget, cx.stop)?;
    Ok(flat.into_iter().map(|run| (run, None)).collect())
}

/// The direction `way` in the plane of `frame`, by its own parts along the axes: no point far out is
/// made of it, which would lose its last bits.
fn way_seen(frame: &Frame, way: Vec3) -> Vec2 {
    Vec2::new(way.dot(frame.x().into()), way.dot(frame.y().into()))
}

/// The convex `outline` of lines in `frame`, less what lies along the direction of `until` past its
/// distance from its point. `None` where that leaves no region, to `tol`.
fn short_of_station(
    outline: &[Segment],
    frame: &Frame,
    (from, along, until): (Point3, Vec3, f64),
    tol: f64,
) -> Option<Vec<Segment>> {
    let from = seen(frame, from);
    let along = way_seen(frame, along);
    let past = |p: Point2| (p - from).dot(along) - until;
    let mut kept: Vec<Point2> = Vec::with_capacity(outline.len() + 1);
    for s in outline {
        let (a, b) = (s.start(), s.end());
        let (pa, pb) = (past(a), past(b));
        if pa <= 0.0 {
            kept.push(a);
        }
        if (pa < 0.0 && pb > 0.0) || (pa > 0.0 && pb < 0.0) {
            kept.push(a + (b - a) * (pa / (pa - pb)));
        }
    }
    kept.dedup_by(|a, b| (*a - *b).length() <= tol);
    while kept.len() > 1
        && let (Some(&a), Some(&b)) = (kept.first(), kept.last())
        && (a - b).length() <= tol
    {
        kept.pop();
    }
    if kept.len() < 3 {
        return None;
    }
    let next = kept.iter().cycle().skip(1);
    Some(
        kept.iter()
            .zip(next)
            .map(|(&a, &b)| Segment::line(a, b))
            .collect(),
    )
}

/// How far along a picked edge a run holds its blend ([`covered_until`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Covered {
    /// To where its walls end it themselves, or it is not said.
    ByWalls,
    /// To this station ([`Leaning::until`]).
    To((Point3, Vec3, f64)),
    /// Not established: a round's foot whose farthest place is not known to the resolution.
    Unread,
}

/// Where the feet of `run` and of its `rounds` end along the picked edge of `reached`, one of them the foot
/// it names. [`Covered::ByWalls`] where the run is not that wall's, or where the material is its
/// walls' common part (`convex`) and one of them, square across the edge there, ends it itself: one
/// that faces back along the edge, or stands in a union, ends nothing there.
///
/// A flat wall's foot is straight and ends farthest at one of its ends. A round's arc can reach farther
/// between them: its farthest place is enclosed, however the arc is written. Each foot is paid.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn covered_until(
    body: &Brep,
    (run, rounds): (&[Foot], &[Rounded]),
    convex: bool,
    reached: &Reached,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Covered, InsertError> {
    let arcs = || rounds.iter().flat_map(|r| r.feet.iter().copied());
    let feet = run.len() + arcs().count();
    budget.charge(feet as u64).map_err(Halt::Exhausted)?;
    let mut feet = run.iter().map(|&(g, _)| g).chain(arcs());
    if !feet.any(|g| g == reached.foot) {
        return Ok(Covered::ByWalls);
    }
    let seen_along = || {
        let (at, _) = end_on(body, reached.foot, reached.pick)?;
        let own = ends(body, reached.pick)?;
        let v = ends(body, reached.foot)?
            .into_iter()
            .find(|v| own.contains(v))?;
        Some((at, leaving(body, reached.pick, v)?))
    };
    let Some((at, along)) = seen_along() else {
        return Ok(Covered::ByWalls);
    };
    let station = |g: EdgeId, s: f64| Some((edge_point(body, g, s)? - at).dot(along));
    let tol = body.resolution().approx().mm();
    let mut until = 0.0_f64;
    for &(g, _) in run {
        opening::pay(budget, cx.stop)?;
        let (Some(a), Some(z)) = (station(g, 0.0), station(g, 1.0)) else {
            return Ok(Covered::ByWalls);
        };
        until = until.max(a).max(z);
    }
    for g in arcs() {
        opening::pay(budget, cx.stop)?;
        let Some((curve, over)) = curve_over(body, g) else {
            return Ok(Covered::Unread);
        };
        let Some(far) = farthest(curve, over, (at, along), tol, budget, cx.stop)
            .or_else(|why| failed(why, g, cx).map(|()| None))?
        else {
            return Ok(Covered::Unread);
        };
        until = until.max(far);
    }
    let ended = convex
        && run.iter().any(|&(g, w)| {
            let across = scx_bodyq::outward_plane(body, w).is_ok_and(|p| {
                p.outward.cross(along).length() <= SQUARE && p.outward.dot(along) > 0.0
            });
            across && station(g, 0.0).is_some_and(|s| (s - until).abs() <= tol)
        });
    Ok(if ended {
        Covered::ByWalls
    } else {
        Covered::To((at, along, until))
    })
}

/// How far `curve` over `over` reaches along the unit direction `along` from `at`: at the stationary
/// places of a circle or an ellipse, of another curve enclosed over its spans
/// ([`Curve::reach_along_within`]). `None` where the enclosure is wider than `tol`.
///
/// # Errors
///
/// A spent budget or a stop.
fn farthest(
    curve: &Curve,
    over: Extent1d,
    (at, along): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let ends = (over.min(), over.max());
    let read = curve.reach_along_within(ends, along, at, budget, stop)?;
    Ok(read
        .map(|[_, far]| far)
        .filter(|far| far.hi - far.lo <= tol)
        .map(|far| far.hi))
}

/// The arcs of `rounds` seen in `frame`, as lines whose hull holds them ([`outline_round`]), with
/// `pad` the room the box around them has. `None` where one has none.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn outline_rounds(
    body: &Brep,
    rounds: &[Rounded],
    (frame, pad): (&Frame, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Segment>>, InsertError> {
    let mut out = Vec::new();
    for &g in rounds.iter().flat_map(|r| &r.feet) {
        let Some(arc) = outline_round(body, g, (frame, pad), budget, cx)? else {
            return Ok(None);
        };
        out.extend(arc);
    }
    Ok(Some(out))
}

/// The arc of the earlier round with the foot `g`, seen in `frame`, as lines whose hull holds it: its hulls'
/// points in [`SAMPLES`] pieces, each paid. `None` where it has no hull, or one whose rounding is more than
/// `pad`, by which the box made around the lines is grown.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn outline_round(
    body: &Brep,
    g: EdgeId,
    (frame, pad): (&Frame, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Segment>>, InsertError> {
    let Some((curve, over)) = curve_over(body, g) else {
        return Ok(None);
    };
    let mut points: Vec<Point2> = Vec::new();
    let at = |i: u32| over.evaluate(f64::from(i) / f64::from(SAMPLES));
    for i in 0..SAMPLES {
        let take = |hull: &[Point3], off: f64| {
            points.extend(hull.iter().map(|&p| seen(frame, p)));
            // `off` in each of three coordinates is less than twice it in any direction; not so for a NaN
            2.0 * off <= pad
        };
        match curve.walk_hull(at(i), at(i + 1), budget, cx.stop, take) {
            Ok(Some(true)) => {}
            Ok(_) => return Ok(None),
            Err(why) => {
                failed(why, g, cx)?;
                return Ok(None);
            }
        }
    }
    points.dedup();
    Ok(Some(
        points
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(Segment::line(*a, *b)),
                _ => None,
            })
            .collect(),
    ))
}

/// The walls of `leaning`, each with its place there, but for those a round is tangent to, and the rounds. Such
/// a wall is a side of the round's block: the round's end on it is put in the wall's plane, so the two are
/// one. Each pair is paid.
///
/// # Errors
///
/// A spent budget or a stop.
fn off_rounds(
    leaning: &Leaning,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<WallsOffRounds, Halt> {
    let mut rounds = leaning.rounds.clone();
    let own: BTreeSet<usize> = leaning.round.iter().map(|(i, _)| *i).collect();
    let mut walls = Vec::with_capacity(leaning.walls.len());
    for (i, &wall) in leaning.walls.iter().enumerate() {
        let mut held = false;
        if !own.contains(&i) {
            for round in &mut rounds {
                opening::pay(budget, stop)?;
                if let Some(end) = round.end_on_wall(wall, tol)
                    && let Some(out) = round.out.get_mut(end)
                {
                    *out = wall.1 * -1.0;
                    held = true;
                }
            }
        }
        if !held {
            walls.push((i, wall));
        }
    }
    Ok((walls, rounds))
}

/// Walls, each with its place in its run, and rounds ([`off_rounds`]).
type WallsOffRounds = (Vec<(usize, (Point3, Vec3))>, Vec<Rounded>);

/// The column above the face of a run of leaning walls: the region `outline` from the face to
/// `above` in, cut to the walls' material. `None` where a prism or a Boolean gives nothing.
///
/// # Errors
///
/// A spent budget or a stop.
fn leaning_solid(
    column: &WallColumn,
    outline: &[Segment],
    leaning: &Leaning,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let outline = match leaning.until {
        Some(until) => match short_of_station(outline, &column.frame, until, column.tolerance) {
            Some(outline) => outline,
            None => return Ok(None),
        },
        None => outline.to_vec(),
    };
    let Some(slab) = prism(&column.frame, outline, Vec::new(), [-column.above, 0.0], cx)? else {
        return Ok(None);
    };
    let Some(corners) = slab.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let mut kept = leaning.convex.then_some(slab.clone());
    let mut budget = cx.budget();
    let read = off_rounds(leaning, column.tolerance, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    let (walls, rounds) = read?;
    if !rounds.is_empty() && !leaning.convex {
        return Ok(None);
    }
    for round in &rounds {
        let Some(block) = round.block(&corners, cx)? else {
            return Ok(None);
        };
        let Some(so_far) = kept.take() else {
            return Ok(None);
        };
        let Some(done) = op(&so_far, &block, BooleanOp::Intersect, cx)? else {
            return Ok(None);
        };
        kept = Some(done.body);
    }
    for (i, (at, into)) in walls {
        if let Some((_, wall)) = leaning.round.iter().find(|(j, _)| *j == i) {
            let held = match &kept {
                Some(so_far) if leaning.convex => wall.cut(so_far, cx)?,
                _ => wall.cut(&slab, cx)?,
            };
            let Some(held) = held else {
                return Ok(None);
            };
            kept = Some(match kept {
                Some(so_far) if !leaning.convex => {
                    match op(&so_far, &held, BooleanOp::Union, cx)? {
                        Some(done) => done.body,
                        None => return Ok(None),
                    }
                }
                _ => held,
            });
            continue;
        }
        // the half-space's block: past every corner of the box, so the wall's plane alone cuts
        let wide = 2.0
            * corners
                .iter()
                .map(|c| (*c - at).length())
                .fold(column.above, f64::max);
        let Some(frame) = frame_square_to(at, into) else {
            return Ok(None);
        };
        let c = [(-wide, -wide), (wide, -wide), (wide, wide), (-wide, wide)]
            .map(|(x, y)| Point2::new(x, y));
        let square = vec![
            Segment::line(c[0], c[1]),
            Segment::line(c[1], c[2]),
            Segment::line(c[2], c[3]),
            Segment::line(c[3], c[0]),
        ];
        let Some(half) = prism(&frame, square, Vec::new(), [0.0, wide], cx)? else {
            return Ok(None);
        };
        let next = match kept {
            None => half,
            Some(so_far) => {
                let how = if leaning.convex {
                    BooleanOp::Intersect
                } else {
                    BooleanOp::Union
                };
                match op(&so_far, &half, how, cx)? {
                    Some(done) => done.body,
                    None => return Ok(None),
                }
            }
        };
        kept = Some(next);
    }
    match kept {
        Some(walls) if !leaning.convex => {
            Ok(op(&slab, &walls, BooleanOp::Intersect, cx)?.map(|d| d.body))
        }
        kept => Ok(kept),
    }
}

/// What `column` keeps of the face's material: the walls carried on through the face, a cone as its own solid.
/// `None` where a prism or a Boolean gives nothing.
///
/// # Errors
///
/// A spent budget or a stop.
fn column_above(column: &WallColumn, cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
    match (&column.leaning, &column.carried) {
        (Some(leaning), _) => leaning_solid(column, &column.outer, leaning, cx),
        (None, Some(c)) => {
            let under = WallColumn {
                below: 0.0,
                ..column.clone()
            };
            Ok(match carried_solid(&under, c, cx)? {
                Some(Gave::Kept(solid)) => Some(solid),
                _ => None,
            })
        }
        (None, None) => prism(
            &column.frame,
            column.outer.clone(),
            column.holes.clone(),
            [-column.above, 0.0],
            cx,
        ),
    }
}

/// Which cones' feet are planned as walls carried on as their own solids.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cones {
    None,
    /// Those that a picked edge of the face ends at.
    AtEnds,
    Every,
}

/// How near a point some edges are ([`nearest`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Near {
    /// The least distance read; infinite where none is.
    least: f64,
    /// Whether an edge's distance could not be read, so it may be nearer.
    unread: bool,
}

/// The least distance from `p` to the edges `picked`, each read by itself: one that cannot be
/// read hides no other.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn nearest(
    body: &Brep,
    picked: &[EdgeId],
    p: Point3,
    cx: &mut Cx<'_>,
) -> Result<Near, InsertError> {
    nearest_by(picked, cx, |e, cx| {
        let mut budget = cx.budget();
        let found = closest_to_point(body, &[], &[e], p, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.uncounted());
        found.map(|n| n.map(|n| n.distance.mm()))
    })
}

/// [`nearest`] by each edge's distance as `read` gives it.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn nearest_by(
    picked: &[EdgeId],
    cx: &mut Cx<'_>,
    mut read: impl FnMut(EdgeId, &mut Cx<'_>) -> Result<Option<f64>, BodyqError>,
) -> Result<Near, InsertError> {
    let mut near = Near {
        least: f64::INFINITY,
        unread: false,
    };
    for &e in picked {
        match read(e, cx) {
            Ok(Some(d)) => near.least = near.least.min(d),
            Ok(None) => near.unread = true,
            Err(why) => {
                failed(why, e, cx)?;
                near.unread = true;
            }
        }
    }
    Ok(near)
}

/// The whole of the foot `g` seen in `frame`; `None` where it is not read.
fn whole_foot(body: &Brep, g: EdgeId, frame: &Frame) -> Option<Vec<Stretch>> {
    let EdgeShape::Curve { curve, interval } = body.edge(g)?.shape() else {
        return None;
    };
    stretches(curve, *interval, frame)
}

/// The runs of a face, each with its pieces, whose boxes below leave the walls `end_walls` a pick
/// ends on standing (the pick's way, the foot, the whole of it). With such a foot cut away the
/// pick would run on past its end, under that wall and out beyond it, and the blend with it
/// (row PF6714). A box that is not clear of the foot is cut short of it, and a run whose box
/// cannot be is not planned.
///
/// A foot in a planned run is that column's to give back and is no other box's to keep. A run
/// left out plans its feet no more, so the rest are read again without it.
fn clear_of_end_walls(
    mut runs: Vec<(WallColumn, Vec<Segment>)>,
    end_walls: &[(Vec2, EdgeId, Option<Vec<Stretch>>)],
) -> Vec<WallColumn> {
    loop {
        let planned = |g: EdgeId| runs.iter().any(|(c, _)| c.feet.contains(&g));
        let outlines: Vec<Option<Vec<Segment>>> = runs
            .iter()
            .map(|(c, pieces)| {
                let mut outline = c.below_outline.clone();
                for (along, g, foot) in end_walls {
                    if planned(*g) {
                        continue;
                    }
                    let foot = foot.as_deref()?;
                    if !clear_of(&outline, foot, c.tolerance) {
                        outline = short_of(&outline, pieces, foot, *along, c.tolerance)?;
                    }
                }
                Some(outline)
            })
            .collect();
        if outlines.iter().all(Option::is_some) {
            return runs
                .into_iter()
                .zip(outlines)
                .filter_map(|((column, _), outline)| {
                    Some(WallColumn {
                        below_outline: outline?,
                        ..column
                    })
                })
                .collect();
        }
        runs = runs
            .into_iter()
            .zip(outlines)
            .filter_map(|(run, outline)| outline.map(|_| run))
            .collect();
    }
}

/// Each wall loop a convex blend of `size` on the edges `picked` runs into, as the columns
/// [`blend_into_walls`] builds from it (the pin's `plan`, module docs). Empty where there is
/// none.
///
/// `stand`: a pick standing low on the wall's side ([`standing`]) leaves its wall a wall, the
/// column naming it ([`WallColumn::standing`], row PF6819); `false`, such a wall is none. `fronts`: the ends that stop
/// on their front's plane whatever stands at the others ([`fronts::stopping`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn plan(
    body: &Brep,
    picked: &[EdgeId],
    (opts, size, carry, stand): (&BlendOptions, f64, Cones, bool),
    (judged, fronts): (&[Reached], &fronts::Fronts),
    reach: impl Fn(EdgeId, FaceId, &mut Cx<'_>) -> Result<Deep, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Vec<WallColumn>, InsertError> {
    let front_at =
        |face: FaceId, foot: EdgeId, pick: EdgeId| fronts.get(&(face, foot, pick)).copied();
    let mut columns = Vec::new();
    let mut loops = opening::Loops::default();
    let mut seen_faces: Vec<FaceId> = Vec::new();
    let groups = if stand {
        Groups::of(body, picked, cx)?
    } else {
        Groups::default()
    };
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
    // the body's box, read once the first wall loop is found (the pin's 28c70464da)
    let mut corners: Option<[Point3; 8]> = None;
    let resolution = cx.doc.resolution().approx().mm();
    let tolerance = resolution.max(1e-6 * size.max(1.0));
    for &e in picked {
        for f in faces_of(body, e) {
            if seen_faces.contains(&f) {
                continue;
            }
            seen_faces.push(f);
            let Ok(plane) = scx_bodyq::outward_plane(body, f) else {
                continue;
            };
            let (origin, up) = (plane.point, plane.outward);
            // a forward use has its face on the left seen from the side the plane's own normal
            // points to: seen from the outward side, on the right where that is the inside
            let Some(Surface::Plane(natural)) = body.face(f).map(scx_brep::Face::surface) else {
                continue;
            };
            let against = natural.frame().z().as_vec().dot(up) < 0.0;
            let Some(frame) = frame_square_to(origin, up) else {
                continue;
            };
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
            // the face's loops' uses, in order: each edge with whether the loop runs against it
            let edges: Vec<(EdgeId, bool)> = match body.face(f) {
                Some(face) => face
                    .uses()
                    .map(|u| (u.edge().id(), u.sense() == Sense::Reversed))
                    .collect(),
                None => continue,
            };
            // the picks that may stand on a wall here, and the others
            let clear = if stand {
                standing(body, picked, &groups, &edges)
            } else {
                Vec::new()
            };
            let held: Vec<EdgeId> = picked
                .iter()
                .copied()
                .filter(|q| !clear.contains(q))
                .collect();
            for (g, reversed) in edges {
                if picked.contains(&g) || feet.iter().any(|&(x, _)| x == g) {
                    continue;
                }
                let mut budget = cx.budget();
                let concave = concave_edge(body, g, size, &mut budget, cx);
                cx.scratch.note_charged(budget.uncounted());
                if concave? != Some(true) {
                    continue;
                }
                let others: Vec<FaceId> =
                    faces_of(body, g).into_iter().filter(|w| *w != f).collect();
                let [w] = others.as_slice() else {
                    continue;
                };
                // a wall a picked edge runs on is blended itself, never given back whole (a
                // pocket's next side, its rim chamfered with this one, row PF5612): the run of
                // this face's feet ends at it (an open run's end, below)
                if blended(body, *w, g, &held, size, cx)? {
                    continue;
                }
                if scx_bodyq::outward_plane(body, *w).is_err()
                    && RoundWall::of(body, *w, up).is_none()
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
                continue;
            }
            let corners = match corners {
                Some(c) => c,
                None => match body.bounding_box() {
                    Some(b) => *corners.insert(b.corners()),
                    None => return Ok(Vec::new()),
                },
            };
            let below = corners
                .iter()
                .map(|c| (*c - origin).dot(up))
                .fold(0.0_f64, f64::max)
                + size;
            let on_face: Vec<EdgeId> = picked
                .iter()
                .copied()
                .filter(|&q| faces_of(body, q).contains(&f))
                .collect();
            // a wall carried on as its own solid (a cone's foot, row PF5612): its column the
            // band's box, the box of the foot within a size (the band's width) and of the
            // face's picks within two (their band and a size to spare), over the box below and
            // the column above, in the wall's solid; not where a pick lies inside that solid
            // (it would be given back unblended)
            for &(g, c) in &cones {
                if far_run(body, &[g], &on_face, REACH * size, cx)? {
                    continue;
                }
                let (Some(a), Some(b)) = (
                    rect_of(body, &[g], &frame, size),
                    rect_of(body, &on_face, &frame, 2.0 * size),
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
            let found = if feet.is_empty() {
                Vec::new()
            } else {
                chains(body, &feet).unwrap_or_default()
            };
            // the face's runs that can be planned, each with its pieces
            let mut boxed: Vec<(WallColumn, Vec<Segment>)> = Vec::new();
            // the runs with a leaning wall (row PF6516): its feet and the square planar ones
            // that close no loop
            let mut open = slanted.clone();
            if !slanted.is_empty() {
                let in_loop = |g: EdgeId| {
                    found
                        .iter()
                        .any(|c| c.closed && c.edges.iter().any(|&(x, _)| x == g))
                };
                open.extend(planar.iter().filter(|(g, _)| !in_loop(*g)));
            }
            let mut leant: Vec<EdgeId> = Vec::new();
            // the picks beside the feet of those runs
            let mut budget = cx.budget();
            let beside_feet = if slanted.is_empty() {
                Ok(BTreeMap::new())
            } else {
                picks_beside(
                    body,
                    f,
                    on_face.iter().copied(),
                    &mut loops,
                    &mut budget,
                    cx.stop,
                )
            };
            cx.scratch.note_charged(budget.uncounted());
            let beside_feet = beside_feet?;
            let (joined, left_out) = if slanted.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                // (at a sharp edge the contact line lies farther in than the size; asked only beside
                // curved walls)
                let mut blend = [0.0_f64; 2];
                for &q in on_face.iter().filter(|_| !curved.is_empty()) {
                    blend[0] = blend[0].max(reach(q, f, cx)?.most());
                    for w in faces_of(body, q) {
                        blend[1] = blend[1].max(reach(q, w, cx)?.most());
                    }
                }
                let mut budget = cx.budget();
                let set = (size, blend, &frame);
                let read = rounded_runs(body, up, (&open, &curved), &on_face, set, &mut budget, cx);
                cx.scratch.note_charged(budget.uncounted());
                read?
            };
            leant.extend(left_out);
            let mut carried: Vec<(ReadRun, Vec<Rounded>)> = Vec::new();
            if round_walls {
                let mut picks = PicksOn {
                    deep: Vec::with_capacity(on_face.len()),
                    ends: BTreeSet::new(),
                };
                for &q in &on_face {
                    picks.deep.push((q, reach(q, f, cx)?.most()));
                    picks.ends.extend(ends(body, q).into_iter().flatten());
                }
                let mut budget = cx.budget();
                let mut read = Ok(());
                for RoundedRun { walls: run, rounds } in joined {
                    if !rounds.is_empty() {
                        carried.push(((run, None), rounds));
                        continue;
                    }
                    let on = (up, &frame, size);
                    match carried_run(body, run, on, &picks, &mut budget, cx) {
                        Ok(more) => carried.extend(more.into_iter().map(|run| (run, Vec::new()))),
                        Err(e) => {
                            read = Err(e);
                            break;
                        }
                    }
                }
                cx.scratch.note_charged(budget.uncounted());
                read?;
            } else {
                let runs = joined.into_iter();
                carried.extend(runs.map(|run| ((run.walls, None), run.rounds)));
            }
            for ((run, read), rounds) in carried {
                let walls = run.iter().map(|&(g, _)| g);
                let feet: Vec<EdgeId> = walls
                    .chain(rounds.iter().flat_map(|r| r.feet.iter().copied()))
                    .collect();
                if !run.iter().any(|foot| slanted.contains(foot)) {
                    continue;
                }
                // walls that start where a pick ends and cover none of it hold nothing of its blend: carried
                // on through the face they would hold nearly all of it (row PF8833)
                if !judged.iter().any(|r| r.side == f && feet.contains(&r.foot))
                    && crate::side_trim::past_the_ends(body, f, &feet, &on_face)
                {
                    continue;
                }
                if far_run(body, &feet, &on_face, REACH * size, cx)? {
                    continue;
                }
                let read = if read.is_some() {
                    read
                } else {
                    let mut budget = cx.budget();
                    let on = (up, &frame, size);
                    let read = leaning_walls(body, &run, on, (&mut budget, cx.stop));
                    cx.scratch.note_charged(budget.uncounted());
                    read?
                };
                let Some((mut walls, mut outline)) = read else {
                    continue;
                };
                // a round between walls that stand on their half-spaces' union is not carried on
                if !rounds.is_empty() && !walls.convex {
                    leant.extend(&feet);
                    continue;
                }
                walls.rounds.clone_from(&rounds);
                // (a run that several picks meet keeps all its walls' planes hold, for a station of
                // one pick bounds nothing beside another)
                let mut here = judged
                    .iter()
                    .filter(|r| r.side == f && feet.contains(&r.foot));
                if let ([_], Some(beside), None) = (on_face.as_slice(), here.next(), here.next()) {
                    let of = (&*run, &*rounds);
                    let mut budget = cx.budget();
                    let read = covered_until(body, of, walls.convex, beside, &mut budget, cx);
                    cx.scratch.note_charged(budget.uncounted());
                    match read? {
                        Covered::ByWalls => {}
                        Covered::To(station) => walls.until = Some(station),
                        // it would give back too much, or too little
                        Covered::Unread => {
                            leant.extend(&feet);
                            continue;
                        }
                    }
                }
                let mut budget = cx.budget();
                let arcs = outline_rounds(body, &rounds, (&frame, GROW * size), &mut budget, cx);
                cx.scratch.note_charged(budget.uncounted());
                let Some(arcs) = arcs? else {
                    leant.extend(&feet);
                    continue;
                };
                outline.extend(arcs);
                let mut budget = cx.budget();
                let read = feet_of_run(&feet, &beside_feet, &mut budget, cx.stop);
                cx.scratch.note_charged(budget.uncounted());
                let (of_run, at_ends) = read?;
                // one flat wall on one straight foot that ends several picks holds the blend of each on its
                // whole plane, which it is then the only bound of (row PF13424)
                let alone = feet.len() == 1 && walls.round.is_empty() && walls.until.is_none();
                walls.holds_all = alone
                    && matches!(at_ends.as_slice(), [(_, [_, p]), rest @ ..]
                        if rest.iter().any(|(_, [_, q])| q != p));
                let mut spanned = outline.clone();
                for &q in &on_face {
                    let part = (walls.holds_all && goes_round(&beside_feet, q)).then_some(&corners);
                    let under = run
                        .iter()
                        .filter_map(|&at| carried_under(body, (q, part), at, up, size));
                    spanned.extend(
                        under.map(|[a, z]| Segment::line(seen(&frame, a), seen(&frame, z))),
                    );
                }
                // a pick that ends on a round ends on no plane: on the run as a whole, or not here
                let on_round = |i: usize| i >= run.len();
                let ends_on_round = at_ends.iter().any(|&(i, _)| on_round(i));
                if ends_on_round && !(walls.convex && opts.wall_foot == WallFoot::Stop) {
                    leant.extend(&feet);
                    continue;
                }
                // where each end's blend ends, and as far on as it stops on a front's plane there
                let mut ended = BTreeMap::new();
                if walls.convex {
                    for &(_, [g, q]) in &at_ends {
                        let deep = reach(q, f, cx)?;
                        let at = ((f, natural), [g, q]);
                        let set = (opts, resolution);
                        let mut end = if front_at(f, g, q).is_some() {
                            Some((Bound::Around, true))
                        } else {
                            ends_on(body, at, &of_run, (deep, size), set, &mut loops, cx)?
                        };
                        if matches!(end, Some((_, true))) {
                            let own = (deep.most(), size, up);
                            match stop_plane(body, [g, q], own, corners, &frame) {
                                Some(on) => spanned.extend(on),
                                // not known how far it holds the blend: no route
                                None => end = None,
                            }
                        }
                        ended.insert([g, q], end);
                    }
                }
                // (a round's foot that leads back bounds the blend with a part of its arc alone)
                let whole = |&(i, at): &(usize, [EdgeId; 2])| {
                    let end = ended.get(&at).and_then(Option::as_ref);
                    !on_round(i) || matches!(end, Some((Bound::Across { until: None, .. }, _)))
                };
                if !at_ends.iter().all(whole) {
                    leant.extend(&feet);
                    continue;
                }
                let Some(rect_corners) = box_around(&spanned, GROW * size) else {
                    continue;
                };
                let [c0, _, c2, _] = rect_corners;
                let rect = outline_of(&rect_corners);
                let off_face = || picked.iter().filter(|q| !on_face.contains(q));
                // the picks its feet end, and how each runs on past there
                let ends_there = at_ends.iter().map(|&(_, at)| at);
                let on: Vec<RunOn> = ends_there
                    .filter_map(|at| runs_on(body, at, tolerance))
                    .collect();
                // the box below is taken away to the part's end past a wall that ends a picked
                // edge, as the loops' (below; row PF6593), not where a pick stands over that
                let far = run_on(&rect_corners, corners, &on, GROW * size, &frame);
                let [f0, _, f2, _] = far;
                let over_far = Over::Box([f0, f2]);
                let nothing_over =
                    lowest_pick(body, off_face(), &frame, over_far, tolerance, cx)?.is_none();
                // it holds walls only, as the loops': up to two sizes short of the lowest
                // picked edge over it, none where that leaves nothing
                let (below_outline, below, standing) = if nothing_over {
                    (outline_of(&far), below, Vec::new())
                } else {
                    let over = Over::Box([c0, c2]);
                    let (below, on) =
                        match lowest_pick(body, off_face(), &frame, over, tolerance, cx)? {
                            None => (below, Vec::new()),
                            Some(lowest) if lowest - 2.0 * size > tolerance => {
                                (below.min(lowest - 2.0 * size), Vec::new())
                            }
                            Some(_) => {
                                let off = ([clear.as_slice(), &held], &groups);
                                let on =
                                    all_standing(body, off, &on_face, &frame, over, tolerance, cx)?;
                                match on {
                                    Some(on) => (below, on),
                                    None => continue,
                                }
                            }
                        };
                    (rect.clone(), below, on)
                };
                // the walls of the run that end a picked edge of the face
                let mut ends = Vec::new();
                for &(i, [g, q]) in &at_ends {
                    let wall = walls.walls.get(i).copied();
                    if wall.is_none() && !on_round(i) {
                        continue;
                    }
                    let Some(on) = runs_on(body, [g, q], tolerance) else {
                        continue;
                    };
                    let past = run_on(&rect_corners, corners, &[on], GROW * size, &frame);
                    let past = (past != rect_corners).then(|| outline_of(&past));
                    let Some(end) = EndWall::new(body, [g, q], (rect.clone(), past)) else {
                        continue;
                    };
                    let mut others = Vec::new();
                    let mut beside_it = Vec::new();
                    let mut ran = Some(0.0);
                    let mut on_plane = false;
                    // (walls that stand on their half-spaces' union hold all past the
                    // end's own plane)
                    if walls.convex {
                        match ended.remove(&[g, q]).flatten().map(|(end, _)| end) {
                            // (flat walls: their feet are straight, and none leads back)
                            Some(Bound::Across { until: Some(_), .. }) => {
                                return Ok(Vec::new());
                            }
                            Some(Bound::Across { feet: by, past, .. }) => {
                                ran = past;
                                let rest = feet.iter().zip(&walls.walls).enumerate();
                                let by: BTreeSet<EdgeId> = by.into_iter().collect();
                                others.extend(
                                    rest.filter(|&(j, (e, _))| j != i && by.contains(e))
                                        .map(|(_, (_, &w))| w),
                                );
                                beside_it.extend(
                                    rounds
                                        .iter()
                                        .filter(|r| r.feet.iter().any(|g| by.contains(g)))
                                        .cloned(),
                                );
                            }
                            Some(Bound::Around) => on_plane = true,
                            // not known where the blend ends: no route, not one that
                            // gives all of it back
                            None => return Ok(Vec::new()),
                        }
                    }
                    ends.push(EndWall {
                        plane: wall,
                        others,
                        rounds: beside_it,
                        ran,
                        on_plane,
                        front: front_at(f, g, q),
                        ..end
                    });
                }
                leant.extend(&feet);
                let column = WallColumn {
                    frame,
                    outer: rect,
                    holes: Vec::new(),
                    below,
                    above: ABOVE * size,
                    below_outline,
                    tolerance,
                    face: f,
                    feet,
                    ends,
                    carried: None,
                    leaning: Some(walls),
                    standing,
                };
                boxed.push((column, outline));
            }
            // the picked edges whose ends' walls are planned, both ends together: the box below
            // takes both walls away, so one left out would be cut under (row PF6593). Where the
            // face closes to a point at either end (a wall's foot meets the edge at an acute
            // angle, the pin's `FaceClosesToPoint`, row PF5420); or, at any angle, where the
            // blend was judged to reach a foot on this face (a window's filled corner past its
            // straight or widening side, row PF6617). Plain square or open ends name the size
            // that fits instead (SolidCraft's chamfer wider than its wall)
            let on_this = judged.iter().filter(|j| j.side == f);
            let mut walled: Vec<EdgeId> = on_this.map(|j| j.pick).collect();
            for run in found.iter().filter(|c| !c.closed) {
                let (Some(&(first, _)), Some(&(last, _))) = (run.edges.first(), run.edges.last())
                else {
                    continue;
                };
                for (end, ahead) in [(first, false), (last, true)] {
                    if let Some(g) = beside(body, f, end, ahead, &mut loops, cx)?
                        && picked.contains(&g)
                        && closes_to_point(body, g, end)
                    {
                        walled.push(g);
                    }
                }
            }
            // the walls the face's picks end on, each as the pick's own way, its foot, and the
            // whole of that foot (`None` where it is not read, which nothing is clear of)
            let mut end_walls: Vec<(Vec2, EdgeId, Option<Vec<Stretch>>)> = Vec::new();
            for &q in &on_face {
                for ahead in [false, true] {
                    let Some(g) = beside(body, f, q, ahead, &mut loops, cx)? else {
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
            for Chain {
                edges: chain,
                closed,
            } in found
            {
                // within the blend's reach of a picked edge of this face
                let run: Vec<EdgeId> = chain.iter().map(|&(g, _)| g).collect();
                let mut budget = cx.budget();
                let read = feet_of_run(&run, &BTreeMap::new(), &mut budget, cx.stop);
                cx.scratch.note_charged(budget.uncounted());
                let (of_run, _) = read?;
                // carried on with a leaning wall it runs on into (above)
                if run.iter().any(|g| leant.contains(g)) {
                    continue;
                }
                if far_run(body, &run, &on_face, REACH * size, cx)? {
                    continue;
                }
                // an open run: a wall whose foot runs off the face where the part falls away
                // either side of it (the face's next edges convex), not one that ends on it
                // the run's feet that end a picked edge
                let mut at_pick: Vec<[EdgeId; 2]> = Vec::new();
                if !closed {
                    let (Some(&(first, _)), Some(&(last, _))) = (chain.first(), chain.last())
                    else {
                        continue;
                    };
                    let mut falls = true;
                    for (end, ahead) in [(first, false), (last, true)] {
                        let Some(g) = beside(body, f, end, ahead, &mut loops, cx)? else {
                            falls = false;
                            break;
                        };
                        // the run's end on a picked edge, the wall past the edge's end
                        // (`walled`, above)
                        if picked.contains(&g) {
                            if walled.contains(&g) {
                                at_pick.push([end, g]);
                                continue;
                            }
                            falls = false;
                            break;
                        }
                        let mut budget = cx.budget();
                        let concave = concave_edge(body, g, size, &mut budget, cx);
                        cx.scratch.note_charged(budget.uncounted());
                        let mut next_blended = false;
                        for w in faces_of(body, g) {
                            if w != f && blended(body, w, g, picked, size, cx)? {
                                next_blended = true;
                            }
                        }
                        match concave? {
                            Some(false) => {}
                            // the run's end on a blended wall (a pocket's next side, its rim
                            // picked too): the wall's foot turns onto that side, whose own
                            // column takes it on (row PF5612)
                            Some(true) if next_blended => {}
                            _ => {
                                falls = false;
                                break;
                            }
                        }
                    }
                    if !falls {
                        continue;
                    }
                }
                // the run as seen from the outward side with the face on its left
                let chain: Vec<(EdgeId, bool)> = if against {
                    chain.iter().rev().map(|&(g, r)| (g, !r)).collect()
                } else {
                    chain
                };
                let mut pieces = Vec::with_capacity(chain.len());
                for &(g, reversed) in &chain {
                    let Some(at) = feet.iter().position(|&(x, _)| x == g) else {
                        break;
                    };
                    let Some(&wall) = walls.get(at) else {
                        break;
                    };
                    let Some(over) = interval_of(body, g) else {
                        break;
                    };
                    let Some(p) = piece(body, (g, over), reversed, wall, &frame) else {
                        break;
                    };
                    pieces.push(p);
                }
                if pieces.len() != chain.len() {
                    continue;
                }
                let Some(on) = at_pick
                    .iter()
                    .map(|&at| runs_on(body, at, tolerance))
                    .collect::<Option<Vec<RunOn>>>()
                else {
                    continue;
                };
                let each_foot = pieces.clone();
                // an open run is carried on by its ends' own tangents, so made straight after
                let pieces: Vec<Segment> = if closed {
                    straightened(pieces.into_iter().flatten(), resolution)
                } else {
                    pieces.into_iter().flatten().collect()
                };
                // where each end's blend ends, and as far on as it stops on a front's plane there
                let mut ended = BTreeMap::new();
                let mut spanned = pieces.clone();
                for &[end, pick] in &at_pick {
                    let deep = reach(pick, f, cx)?;
                    let at = ((f, natural), [end, pick]);
                    let set = (opts, resolution);
                    let mut read = if front_at(f, end, pick).is_some() {
                        Some((Bound::Around, true))
                    } else {
                        ends_on(body, at, &of_run, (deep, size), set, &mut loops, cx)?
                    };
                    if matches!(read, Some((_, true))) {
                        let own = (deep.most(), size, up);
                        match stop_plane(body, [end, pick], own, corners, &frame) {
                            Some(on) => spanned.extend(on),
                            None => read = None,
                        }
                    }
                    ended.insert([end, pick], read);
                }
                let Some(near_box) = box_around(&spanned, GROW * size) else {
                    continue;
                };
                // the box below holds walls only: a picked edge running through it above the
                // face (a rim over a slot whose floor is this face, a pick on the wall itself
                // far up it) would be given back unblended with it. The lowest height along the
                // outward normal of a picked edge over a region or its outline (t2's 1218zzCB);
                // the face's own picks, at height 0, are not over it
                let off_face = || picked.iter().filter(|q| !on_face.contains(q));
                // the wall's side: right of the run as the face's loops run it (the face on
                // their left seen from its outward side): within a closed run turning
                // clockwise (a boss), outside one turning counter-clockwise (a pocket's sides
                // round the face), past an open one (a step)
                // a wall that ends a picked edge is taken away to the part's end past it, or
                // the blend, run on past the edge's end, would meet what the box left standing
                // (row PF6593: a size 3.2 refused where 4 built); not where a pick stands over
                // the larger box
                let far_box = run_on(&near_box, corners, &on, GROW * size, &frame);
                let [lo, _, hi, _] = far_box;
                let over_far =
                    lowest_pick(body, off_face(), &frame, Over::Box([lo, hi]), tolerance, cx)?;
                let (box_corners, lowest) = if over_far.is_none() {
                    (far_box, None)
                } else {
                    let [lo, _, hi, _] = near_box;
                    let over = Over::Box([lo, hi]);
                    let lowest = lowest_pick(body, off_face(), &frame, over, tolerance, cx)?;
                    (near_box, lowest)
                };
                let rect = outline_of(&box_corners);
                let run_pieces = pieces.clone();
                let (outer, holes) = if closed {
                    let Some(turn) = turning(body, &chain, &frame) else {
                        continue;
                    };
                    if turn < 0.0 {
                        (pieces, Vec::new())
                    } else {
                        (rect.clone(), vec![pieces])
                    }
                } else {
                    let Some(region) = beyond_open_run(&pieces, &box_corners, resolution) else {
                        continue;
                    };
                    region
                };
                let mut ends = Vec::new();
                for (&(g, _), foot) in chain.iter().zip(&each_foot) {
                    for &[end, pick] in at_pick.iter().filter(|[end, _]| *end == g) {
                        // one foot carried on straight each way: no hole
                        let within =
                            |corners| beyond_open_run(foot, corners, resolution).map(|(o, _)| o);
                        let Some(o) = within(&box_corners) else {
                            continue;
                        };
                        let past = if box_corners == far_box {
                            None
                        } else {
                            let Some(past) = within(&far_box) else {
                                continue;
                            };
                            Some(past)
                        };
                        let Some(wall) = EndWall::new(body, [end, pick], (o, past)) else {
                            continue;
                        };
                        let mut ran = Some(0.0);
                        let mut on_plane = false;
                        let read = ended.remove(&[end, pick]).flatten();
                        let stands = match read.map(|(end, _)| end) {
                            Some(Bound::Across {
                                feet: by,
                                whole,
                                until,
                                past,
                            }) => {
                                ran = past;
                                // the last foot no farther than it bounds the opening
                                let cut = until.zip(by.last().copied());
                                let part = |g: EdgeId, reversed: bool, foot: &[Segment]| {
                                    let Some((over, _)) = cut.filter(|&(_, last)| last == g) else {
                                        return Some(foot.to_vec());
                                    };
                                    let at = feet.iter().position(|&(x, _)| x == g)?;
                                    piece(body, (g, over), reversed, *walls.get(at)?, &frame)
                                };
                                let by: Option<Vec<Vec<Segment>>> = chain
                                    .iter()
                                    .zip(&each_foot)
                                    .filter(|((g, _), _)| by.contains(g))
                                    .map(|(&(g, reversed), foot)| part(g, reversed, foot))
                                    .collect();
                                by.and_then(|by| {
                                    beyond_open_run(&by.concat(), &far_box, resolution)
                                })
                                .map(|region| Some((region, whole)))
                            }
                            Some(Bound::Around) => {
                                on_plane = true;
                                Some(None)
                            }
                            None => None,
                        };
                        // where the blend ends is not known, or not made: no route, not one that
                        // gives all of it back
                        let Some(run) = stands else {
                            return Ok(Vec::new());
                        };
                        ends.push(EndWall {
                            run,
                            ran,
                            on_plane,
                            front: front_at(f, end, pick),
                            ..wall
                        });
                    }
                }
                if ends.len() != at_pick.len() {
                    continue;
                }
                // the box below: the run's whole box where no pick stands over it; else, where
                // the lowest pick over it stands more than its band (a size) and a size to
                // spare above the face, that box up to there (a wall carrying a pick of its
                // own far up it, row PF5612, t2's 1218zzCB: the wall's material above stays
                // in the part, its pick blended there); else an open run's region past it, where
                // no pick stands over that (a pocket's rim chamfered all round, its floor the
                // wall: the other sides' rims stand over the face's side of the run, row
                // PF5612); else the whole box where every pick over it stands clear of the
                // face, blended first as the part is drawn (a low step's top edge, row
                // PF6819); a closed run's is otherwise not planned
                let (below_outline, below, standing) = if let Some(lowest) = lowest {
                    if lowest - 2.0 * size > tolerance {
                        (rect, below.min(lowest - 2.0 * size), Vec::new())
                    } else if !closed
                        && lowest_pick(
                            body,
                            off_face(),
                            &frame,
                            Over::Outline(&outer),
                            tolerance,
                            cx,
                        )?
                        .is_none()
                    {
                        (outer.clone(), below, Vec::new())
                    } else if let Some(on) = all_standing(
                        body,
                        ([&clear, &held], &groups),
                        &on_face,
                        &frame,
                        Over::Box([near_box[0], near_box[2]]),
                        tolerance,
                        cx,
                    )? {
                        (rect, below, on)
                    } else {
                        continue;
                    }
                } else {
                    (rect, below, Vec::new())
                };
                boxed.push((
                    WallColumn {
                        frame,
                        outer,
                        holes,
                        below,
                        above: ABOVE * size,
                        below_outline,
                        tolerance,
                        face: f,
                        feet: run,
                        ends,
                        carried: None,
                        leaning: None,
                        standing,
                    },
                    run_pieces,
                ));
            }
            columns.extend(clear_of_end_walls(boxed, &end_walls));
        }
    }
    Ok(columns)
}

/// The picked edges in groups joined end to end at their vertices (row PF6819), read once for a
/// plan: a chain of any length costs its length.
#[derive(Debug, Default)]
struct Groups {
    of: BTreeMap<EdgeId, usize>,
}

impl Groups {
    /// The groups of `picked`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn of(body: &Brep, picked: &[EdgeId], cx: &mut Cx<'_>) -> Result<Self, InsertError> {
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for &q in picked {
            for v in ends(body, q).into_iter().flatten() {
                at.entry(v).or_default().push(q);
            }
        }
        let mut budget = cx.budget();
        let mut of = BTreeMap::new();
        let mut group = 0;
        let grown = picked.iter().try_for_each(|&first| {
            let mut next = vec![first];
            while let Some(q) = next.pop() {
                if of.contains_key(&q) {
                    continue;
                }
                budget.charge(1)?;
                cx.stop.check()?;
                of.insert(q, group);
                // each vertex's picks are taken once
                for v in ends(body, q).into_iter().flatten() {
                    next.extend(at.remove(&v).into_iter().flatten());
                }
            }
            group += 1;
            Ok(())
        });
        // what a stopped or spent walk read is charged too
        cx.scratch.note_charged(budget.uncounted());
        grown.map(|()| Self { of })
    }

    /// The groups the edges `of` are in.
    fn with(&self, of: impl IntoIterator<Item = EdgeId>) -> BTreeSet<usize> {
        of.into_iter()
            .filter_map(|q| self.of.get(&q).copied())
            .collect()
    }

    /// Whether `q` is in one of `groups`.
    fn holds(&self, groups: &BTreeSet<usize>, q: EdgeId) -> bool {
        self.of.get(&q).is_some_and(|g| groups.contains(g))
    }
}

/// The `picked` edges that may stand on a wall over the face whose loops are `face` (row
/// PF6819): neither they nor any pick joined to them end to end meets the face at a vertex, so
/// they share no corner with a pick on it or with a wall's foot, and are blended apart from it.
fn standing(
    body: &Brep,
    picked: &[EdgeId],
    groups: &Groups,
    face: &[(EdgeId, bool)],
) -> Vec<EdgeId> {
    let on: BTreeSet<VertexId> = face
        .iter()
        .filter_map(|&(g, _)| ends(body, g))
        .flatten()
        .collect();
    let meets = |q: &EdgeId| ends(body, *q).is_none_or(|vs| vs.iter().any(|v| on.contains(v)));
    let held = groups.with(picked.iter().copied().filter(meets));
    picked
        .iter()
        .copied()
        .filter(|&q| !groups.holds(&held, q))
        .collect()
}

/// The picks blended before a wall's column is given back (row PF6819): those of `clear`
/// ([`standing`]) over the region `over` of `frame`'s plane, with the picks joined to them.
/// `None` where one of `held`, the other picks, stands over it too, but for the face's own
/// `on_face`.
///
/// # Errors
///
/// A spent budget or a stop.
fn all_standing(
    body: &Brep,
    ([clear, held], groups): ([&[EdgeId]; 2], &Groups),
    on_face: &[EdgeId],
    frame: &Frame,
    over: Over<'_>,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let held = held.iter().filter(|q| !on_face.contains(q));
    if lowest_pick(body, held, frame, over, tolerance, cx)?.is_some() {
        return Ok(None);
    }
    let mut on = BTreeSet::new();
    for q in clear {
        if !groups.holds(&on, *q)
            && lowest_pick(body, core::iter::once(q), frame, over, tolerance, cx)?.is_some()
        {
            on.extend(groups.with([*q]));
        }
    }
    Ok(Some(
        clear
            .iter()
            .copied()
            .filter(|&q| groups.holds(&on, q))
            .collect(),
    ))
}

/// The asks and options of the picks `on`, or of the others (`want` false): each ask with its
/// edges among them, none left empty; the setbacks along those edges, the corner styles at
/// their ends. `None` where a law's own edges are parted.
pub(crate) fn asks_of(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    on: &[EdgeId],
    want: bool,
) -> Option<(Vec<BlendAsk>, BlendOptions)> {
    let kept = |e: &EdgeId| on.contains(e) == want;
    let mut out = Vec::with_capacity(asks.len());
    for a in asks {
        let edges: Vec<EdgeId> = a.edges.iter().copied().filter(kept).collect();
        if edges.is_empty() {
            continue;
        }
        if matches!(a.size, Size::Law(_)) && edges.len() != a.edges.len() {
            return None;
        }
        out.push(BlendAsk { edges, ..a.clone() });
    }
    let opts = BlendOptions {
        setbacks: opts
            .setbacks
            .iter()
            .filter(|s| kept(&s.edge))
            .copied()
            .collect(),
        corner_at: opts
            .corner_at
            .iter()
            .filter(|c| {
                on.iter()
                    .filter_map(|&e| body.edge(e))
                    .any(|e| e.ends().contains(&c.vertex))
                    == want
            })
            .copied()
            .collect(),
        ..opts.clone()
    };
    Some((out, opts))
}

/// A picked edge of [`blend_into_walls`]: the edge, its ask's index, and its reach, the ask's
/// largest length ([`Size::scale`]: a constant round's radius, an equal chamfer's distance, an
/// unequal or angle chamfer's larger setback asked, a chord width, a law's top value), which
/// bounds the walls' search; each blend's own section decides where it meets them.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Pick {
    pub(crate) edge: EdgeId,
    pub(crate) ask: usize,
    pub(crate) reach: f64,
}

/// Each asked edge as a [`Pick`], in ask order (row PF5612: every convex section, each ask its
/// own size, t2's 1218zz91). `None` for an edge asked twice or a size that is not finite and
/// above zero.
pub(crate) fn picks(asks: &[BlendAsk]) -> Option<Vec<Pick>> {
    let Ok(each) = picks_by(asks, |_| Ok::<(), Infallible>(()));
    each
}

/// [`picks`], `pay` told of each ask and each edge before it is read.
///
/// # Errors
///
/// The first `pay` gives.
pub(crate) fn picks_by<E>(
    asks: &[BlendAsk],
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec<Pick>>, E> {
    let mut each: Vec<Pick> = Vec::new();
    let mut seen = BTreeSet::new();
    for (ask, a) in asks.iter().enumerate() {
        pay(1)?;
        let reach = a.size.scale().mm();
        if !(reach.is_finite() && reach > 0.0) {
            return Ok(None);
        }
        for &edge in &a.edges {
            pay(1)?;
            if !seen.insert(edge) {
                return Ok(None);
            }
            each.push(Pick { edge, ask, reach });
        }
    }
    Ok(Some(each))
}

/// The vertex of `body` at `p`, within `tol`: the nearest.
pub(crate) fn vertex_near(body: &Brep, p: Point3, tol: f64) -> Option<VertexId> {
    body.vertices()
        .map(|v| (v.id(), (v.point() - p).length()))
        .filter(|&(_, d)| d <= tol)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(v, _)| v)
}

/// The asks and options of [`blend_into_walls`], and of the blend beside an opening (row PF7443),
/// carried onto the part `without` the walls, or with the opening filled
/// (row PF5612, t2's 1218zz91): each ask keeps its own section and size, its edges the edges
/// found again through its own picks' middles (`found`, by pick), a chamfer's first face the
/// piece of it the edit `before` kept beside the ask's edges, a law's first vertex the vertex
/// at its place and its placed edges their images; each setback and corner style on the
/// vertex at its place and the edges found again, once where two picks ask the same of one
/// edge. `None` where any of them has no image.
pub(crate) fn carried(
    body: &Brep,
    without: &Brep,
    before: &Changes,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    each: &[Pick],
    found: &[Vec<EdgeId>],
    tolerance: f64,
) -> Option<(Vec<BlendAsk>, BlendOptions)> {
    let free = |_| Ok::<(), Infallible>(());
    let Ok(on) = carried_by(
        (body, without, before),
        (asks, opts),
        (each, found),
        tolerance,
        free,
    );
    on
}

/// The images of the picks and of the other edges an ask or an option names ([`carried_by`]).
struct Images<'a> {
    without: &'a Brep,
    /// The pick each picked edge is.
    picked: BTreeMap<EdgeId, usize>,
    found: &'a [Vec<EdgeId>],
    /// What the edit kept of the part's edges: read only where a law or an option names one.
    kept: Option<KeptIndex<EdgeId>>,
}

impl Images<'_> {
    /// An edge's images: a pick's edges found again, else what the edit kept of it.
    fn of<E>(
        &self,
        old: EdgeId,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Vec<EdgeId>, E> {
        pay(1)?;
        let mut out = Vec::new();
        if let Some(&j) = self.picked.get(&old) {
            for &e in self.found.get(j).into_iter().flatten() {
                pay(1)?;
                out.push(e);
            }
        } else if let Some(kept) = &self.kept {
            for e in kept.of(old) {
                pay(1)?;
                if self.without.edge(e).is_some() {
                    out.push(e);
                }
            }
        }
        Ok(out)
    }

    /// The images of `old` that end at `at`, all of them where that is not given; `None` where one is
    /// no edge, or none is left.
    fn ending_at<E>(
        &self,
        old: EdgeId,
        at: Option<VertexId>,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<Vec<EdgeId>>, E> {
        let mut out = Vec::new();
        for e in self.of(old, pay)? {
            let Some(edge) = self.without.edge(e) else {
                return Ok(None);
            };
            if at.is_none_or(|v| edge.ends().contains(&v)) {
                out.push(e);
            }
        }
        Ok((!out.is_empty()).then_some(out))
    }
}

/// [`carried`], `pay` told of each record, image, use of an edge and vertex before it is read, and at
/// once, before them, of the lists that are copied whole.
///
/// # Errors
///
/// The first `pay` gives.
#[allow(clippy::type_complexity)]
pub(crate) fn carried_by<E>(
    (body, without, before): (&Brep, &Brep, &Changes),
    (asks, opts): (&[BlendAsk], &BlendOptions),
    (each, found): (&[Pick], &[Vec<EdgeId>]),
    tolerance: f64,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<(Vec<BlendAsk>, BlendOptions)>, E> {
    let pay = &mut pay;
    let mut picked: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut of_ask: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (j, p) in each.iter().enumerate() {
        pay(1)?;
        picked.entry(p.edge).or_insert(j);
        of_ask.entry(p.ask).or_default().push(j);
    }
    // each history is read once, and only where something names an entity of the part
    let (mut laws, mut sided) = (false, false);
    for a in asks {
        pay(1)?;
        laws |= matches!(a.size, Size::Law(_));
        sided |= matches!(&a.size, Size::Chamfer(c) if !matches!(c, Chamfer::Equal(_)));
    }
    let named = laws
        || !(opts.setbacks.is_empty()
            && opts.edge_turns.is_empty()
            && opts.edge_extensions.is_empty());
    let kept = if named {
        Some(before.edges.kept_index(&mut *pay)?)
    } else {
        None
    };
    let faces = if sided {
        Some(before.faces.kept_index(&mut *pay)?)
    } else {
        None
    };
    let images = Images {
        without,
        picked,
        found,
        kept,
    };
    let vertex = |old: VertexId, pay: &mut dyn FnMut(usize) -> Result<(), E>| {
        let Some(p) = body.vertex(old).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        let mut near: Option<(f64, VertexId)> = None;
        for v in without.vertices() {
            pay(1)?;
            let d = (v.point() - p).length();
            if d <= tolerance && near.is_none_or(|(least, _)| d < least) {
                near = Some((d, v.id()));
            }
        }
        Ok(near.map(|(_, v)| v))
    };
    // a vertex an option may name: `None` where it names one that is not found
    let named_vertex = |old: Option<VertexId>, pay: &mut dyn FnMut(usize) -> Result<(), E>| {
        let Some(old) = old else {
            return Ok(Some(None));
        };
        Ok(vertex(old, pay)?.map(Some))
    };
    let mut out = Vec::with_capacity(asks.len());
    let mut taken: BTreeSet<EdgeId> = BTreeSet::new();
    for (i, a) in asks.iter().enumerate() {
        let mut edges = Vec::new();
        for &j in of_ask.get(&i).into_iter().flatten() {
            let Some(found) = found.get(j) else {
                return Ok(None);
            };
            for &e in found {
                pay(1)?;
                if taken.insert(e) {
                    edges.push(e);
                }
            }
        }
        let size = match &a.size {
            Size::Chamfer(c) => {
                let mut on = *c;
                if let (Some(old), Some(faces)) = (c.along(), &faces) {
                    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
                    for e in edges.iter().filter_map(|e| without.edge(*e)) {
                        for fin in e.fins() {
                            pay(1)?;
                            beside.insert(fin.face);
                        }
                    }
                    for f in faces.of(old) {
                        pay(1)?;
                        if beside.contains(&f) {
                            on = c.with_along(|_| f);
                            break;
                        }
                    }
                }
                Size::Chamfer(on)
            }
            Size::Law(l) => {
                let Some(from) = vertex(l.from(), &mut *pay)? else {
                    return Ok(None);
                };
                // (copied whole)
                pay(l.pieces() + l.places())?;
                let moved = (**l).clone().moved(from, |e| {
                    let got = images.of(e, pay)?;
                    Ok(match got.as_slice() {
                        [one] => Some(*one),
                        _ => None,
                    })
                })?;
                let Some(moved) = moved else {
                    return Ok(None);
                };
                Size::Law(std::sync::Arc::new(moved))
            }
            size => size.clone(),
        };
        out.push(BlendAsk {
            edges,
            size,
            section: a.section,
        });
    }
    let mut setbacks: Vec<SetBack> = Vec::with_capacity(opts.setbacks.len());
    for s in &opts.setbacks {
        let Some(vertex) = named_vertex(s.vertex, &mut *pay)? else {
            return Ok(None);
        };
        let Some(on) = images.ending_at(s.edge, vertex, pay)? else {
            return Ok(None);
        };
        for edge in on {
            let back = SetBack {
                edge,
                vertex,
                distance: s.distance,
            };
            pay(setbacks.len())?;
            if !setbacks.contains(&back) {
                setbacks.push(back);
            }
        }
    }
    let mut edge_turns: Vec<crate::EdgeTurn> = Vec::with_capacity(opts.edge_turns.len());
    for t in &opts.edge_turns {
        let Some(vertex) = named_vertex(t.vertex, &mut *pay)? else {
            return Ok(None);
        };
        let Some(on) = images.ending_at(t.edge, vertex, pay)? else {
            return Ok(None);
        };
        for edge in on {
            let turn = crate::EdgeTurn { edge, vertex, ..*t };
            pay(edge_turns.len())?;
            if !edge_turns.contains(&turn) {
                edge_turns.push(turn);
            }
        }
    }
    let mut corner_at = Vec::with_capacity(opts.corner_at.len());
    for c in &opts.corner_at {
        let Some(vertex) = vertex(c.vertex, &mut *pay)? else {
            return Ok(None);
        };
        corner_at.push(CornerAt {
            vertex,
            corner: c.corner,
        });
    }
    let mut listed: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for x in &opts.edge_extensions {
        pay(1)?;
        *listed.entry(x.edge).or_default() += 1;
    }
    let mut now = Vec::new();
    for (&e, entries) in &listed {
        for piece in images.of(e, pay)? {
            // at both ends of the piece and of its old edge, that edge's entries
            pay(4 * entries)?;
            now.push((piece, e));
        }
    }
    // (the lists copied whole with the options)
    pay(opts.setbacks.len()
        + opts.edge_turns.len()
        + opts.corner_at.len()
        + 2 * opts.edge_extensions.len())?;
    let opts = BlendOptions {
        setbacks,
        edge_turns,
        corner_at,
        edge_extensions: opts.extensions_on(body, without, now),
        ..opts.clone()
    };
    Ok(Some((out, opts)))
}

/// What a given-back intersection of [`blend_into_walls`] gave.
#[derive(Debug)]
enum Gave {
    /// The part holds something there, given back after the blend.
    Kept(Brep),
    /// The intersection is empty: the geometry holds nothing there.
    Empty,
    /// The Boolean refused: the route is not taken.
    Refused,
}

/// What the part has within the tool, to give back after the blend, from the intersection's
/// outcome `got` (row PF5612, t2's 1218zzAE): never a refusal read as nothing, so a part is
/// never built without what lies there.
fn given(got: Option<Done<scx_boolean::NoItems>>) -> Gave {
    match got {
        None => Gave::Refused,
        Some(d) if d.body.faces().len() == 0 => Gave::Empty,
        Some(d) => Gave::Kept(d.body),
    }
}

/// [`given`] of `body` intersected with `tool`, with the faces of it that came of `body`'s
/// `made` faces.
///
/// # Errors
///
/// A spent budget or a stop.
fn given_back(
    body: &Brep,
    tool: &Brep,
    made: &[MadeFace],
    cx: &mut Cx<'_>,
) -> Result<(Gave, Vec<MadeFace>), InsertError> {
    let got = op(body, tool, BooleanOp::Intersect, cx)?;
    let on = got
        .as_ref()
        .map_or_else(Vec::new, |d| followed(made, &d.changes, &d.body));
    Ok((given(got), on))
}

/// The faces `made`, as they are in `body` after `changes`.
pub(crate) fn followed(made: &[MadeFace], changes: &Changes, body: &Brep) -> Vec<MadeFace> {
    let Ok(out) = followed_by(made, changes, body, |_| Ok::<(), Infallible>(()));
    out
}

/// [`followed`], `pay` told of each record and each face before it is read.
///
/// # Errors
///
/// The first `pay` gives.
pub(crate) fn followed_by<E>(
    made: &[MadeFace],
    changes: &Changes,
    body: &Brep,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let kept = changes.faces.kept_index(&mut pay)?;
    let mut out = Vec::new();
    for m in made {
        pay(1)?;
        for face in kept.of(m.face) {
            pay(1)?;
            if body.face(face).is_some() {
                out.push(MadeFace { face, ..m.clone() });
            }
        }
    }
    Ok(out)
}

/// Whether the face `f` of `body` lies on the face `on` of `other`: the middle of every edge of
/// it does. One that cannot be read does not.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn lies_on(
    body: &Brep,
    f: FaceId,
    other: &Brep,
    on: FaceId,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    for u in face.uses() {
        let e = u.edge().id();
        let Some(m) = edge_middle(body, e) else {
            return Ok(false);
        };
        let mut budget = cx.budget();
        let read = scx_bodyq::face_contains(other, on, m, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.uncounted());
        match read {
            Ok(true) => {}
            Ok(false) => return Ok(false),
            Err(why) => {
                failed(why, e, cx)?;
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The faces `made` of a Boolean's tool, as they are in its result `body` after `changes`.
pub(crate) fn joined_on(made: &[MadeFace], changes: &Changes, body: &Brep) -> Vec<MadeFace> {
    let Ok(out) = joined_by(made, changes, body, |_| Ok::<(), Infallible>(()));
    out
}

/// [`joined_on`], `pay` told of each origin and each face before it is read.
///
/// # Errors
///
/// The first `pay` gives.
pub(crate) fn joined_by<E>(
    made: &[MadeFace],
    changes: &Changes,
    body: &Brep,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let tool = Operand::from_raw(1);
    let mut to: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut goes = |from: &Origin, f: FaceId| {
        if let Origin::Operand(k, Entity::Face(of)) = from
            && *k == tool
        {
            to.entry(*of).or_default().push(f);
        }
    };
    let c = &changes.faces;
    for (f, origins) in &c.created {
        for from in origins {
            pay(1)?;
            goes(from, *f);
        }
    }
    for m in &c.merged {
        pay(1)?;
        for from in &m.taken {
            pay(1)?;
            goes(from, m.survivor);
        }
    }
    let mut out = Vec::new();
    for m in made {
        pay(1)?;
        for &face in to.get(&m.face).into_iter().flatten() {
            pay(1)?;
            if body.face(face).is_some() {
                out.push(MadeFace { face, ..m.clone() });
            }
        }
    }
    Ok(out)
}

/// A pick's cut across its edge, where its edge is straight between planes ([`wedge`]) and
/// its size has fixed setbacks: the wedge and the setback on each of its faces (a chamfer's
/// or a chord width's, a round's radius over the tangent of half the faces' angle). The cut
/// lies within the triangle of the edge and its two contact lines. `None` elsewhere and for a
/// law.
///
/// # Errors
///
/// A spent budget or a stop.
fn section_of(
    body: &Brep,
    p: &Pick,
    ask: &BlendAsk,
    cx: &mut Cx<'_>,
) -> Result<Option<(Wedge, [f64; 2])>, InsertError> {
    let mut budget = cx.budget();
    let w = wedge(body, p.edge, p.reach, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    let Some(w) = w? else {
        return Ok(None);
    };
    Ok(backs_of(&w, &ask.size).map(|backs| (w, backs)))
}

/// The setback of a cut of `size` on each face of the wedge `w` ([`section_of`]); `None` for a law and
/// where it is not read.
pub(crate) fn backs_of(w: &Wedge, size: &Size) -> Option<[f64; 2]> {
    let angle = scx_num::fmath::acos(w.into[0].dot(w.into[1]).clamp(-1.0, 1.0));
    let tan_h = scx_num::fmath::tan(0.5 * angle);
    if !(tan_h > 0.0 && tan_h.is_finite()) {
        return None;
    }
    let backs = match size {
        Size::Radius(r) => [r.mm() / tan_h; 2],
        Size::Law(_) => return None,
        size => size.setbacks(w.edge, w.faces, angle).ok()??,
    };
    backs
        .iter()
        .all(|b| b.is_finite() && *b > 0.0)
        .then_some(backs)
}

/// How far from its edge a pick's cut `section` ([`section_of`]) reaches on either face: its
/// larger setback; without one, [`REACH`] sizes of `p`, the farthest contact line [`plan`]
/// takes (row PF5612, t2's 1218zzCP).
fn cut_reach(p: &Pick, section: Option<&(Wedge, [f64; 2])>) -> f64 {
    section.map_or(REACH * p.reach, |(_, [a, b])| a.max(*b))
}

/// Whether the cut `section` of a pick a carried column protects reaches the wall's material
/// `c` outside the column's box (t2's 1218zzCP: the band box alone does not show the column
/// holds the contact): read on a grid of the cut's triangle, [`SAMPLES`] spans along the edge
/// and four across each setback.
fn reaches_past(column: &WallColumn, c: &Carried, section: &(Wedge, [f64; 2])) -> bool {
    const ACROSS: u32 = 4;
    let (w, [s0, s1]) = section;
    let outline = Extent2d::hull(column.outer.iter().flat_map(|g| [g.start(), g.end()]));
    let tol = column.tolerance;
    let (o, up) = (column.frame.origin(), column.frame.z().as_vec());
    for i in 0..=SAMPLES {
        let at = w.start + (w.end - w.start) * (f64::from(i) / f64::from(SAMPLES));
        for j in 0..=ACROSS {
            for k in 0..=(ACROSS - j) {
                let p = at
                    + w.into[0] * (s0 * f64::from(j) / f64::from(ACROSS))
                    + w.into[1] * (s1 * f64::from(k) / f64::from(ACROSS));
                if !c.holds(p, tol) {
                    continue;
                }
                let q = seen(&column.frame, p);
                let h = (p - o).dot(up);
                if outline.is_none_or(|b| {
                    q.x < b.x_min() - tol
                        || q.y < b.y_min() - tol
                        || q.x > b.x_max() + tol
                        || q.y > b.y_max() + tol
                }) || h < -column.above - tol
                    || h > column.below + tol
                {
                    return true;
                }
            }
        }
    }
    false
}

/// Whether the boxes `boxes` share a part more than `tol` thick on every axis.
fn overlap(boxes: &[Extent3d], tol: f64) -> bool {
    let [x, y, z] = [Axis::X, Axis::Y, Axis::Z].map(|a| {
        let lo = boxes
            .iter()
            .map(|b| b.min_at(a))
            .fold(f64::NEG_INFINITY, f64::max);
        let hi = boxes
            .iter()
            .map(|b| b.max_at(a))
            .fold(f64::INFINITY, f64::min);
        hi - lo > tol
    });
    !boxes.is_empty() && x && y && z
}

/// A box in a frame of its own: `lo` to `hi` in the frame's (x, y, z). A pick's band, a foot
/// and a column's regions are read as these, so a turned edge's box follows the edge (t2's
/// 1218zzDN: the world box of a 20-long edge turned off the axes spans 11.55 on each axis, and
/// two such boxes met where the cuts lie far apart).
#[derive(Debug, Clone, Copy)]
struct Boxed {
    frame: Frame,
    lo: Point3,
    hi: Point3,
}

impl Boxed {
    /// The world box `b`.
    fn world(b: &Extent3d) -> Option<Self> {
        Some(Self {
            frame: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X)?,
            lo: b.min(),
            hi: b.max(),
        })
    }

    /// The box in `frame` of the outline `outline` over `span` along its z axis.
    fn of_outline(frame: &Frame, outline: &[Segment], span: [f64; 2]) -> Option<Self> {
        let mut hull = Hull2d::EMPTY;
        for g in outline {
            hull.add_extent(g.bounds()?);
        }
        let b = hull.finish()?;
        Some(Self {
            frame: *frame,
            lo: Point3::new(b.x_min(), b.y_min(), span[0]),
            hi: Point3::new(b.x_max(), b.y_max(), span[1]),
        })
    }

    /// Its eight corners in the world.
    fn corners(&self) -> [Point3; 8] {
        let (lo, hi) = (self.lo, self.hi);
        [0, 1, 2, 3, 4, 5, 6, 7].map(|i| {
            self.frame.to_world(Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            ))
        })
    }

    /// Its frame's axes.
    fn axes(&self) -> [Vec3; 3] {
        [
            self.frame.x().into(),
            self.frame.y().into(),
            self.frame.z().into(),
        ]
    }

    /// The world box holding it.
    fn extent(&self) -> Option<Extent3d> {
        Extent3d::hull(self.corners())
    }

    /// The box as a solid: its outline in its frame's plane over its z span.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn solid(&self, cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
        let (lo, hi) = (self.lo, self.hi);
        let (c0, c1, c2, c3) = (
            Point2::new(lo.x, lo.y),
            Point2::new(hi.x, lo.y),
            Point2::new(hi.x, hi.y),
            Point2::new(lo.x, hi.y),
        );
        let outer = vec![
            Segment::line(c0, c1),
            Segment::line(c1, c2),
            Segment::line(c2, c3),
            Segment::line(c3, c0),
        ];
        prism(&self.frame, outer, Vec::new(), [lo.z, hi.z], cx)
    }
}

/// A convex solid as the separating-axis test reads it: its corners, its faces' normals and
/// its edges' directions (a segment: its two ends and its direction, no faces).
#[derive(Debug, Clone)]
struct Hull {
    points: Vec<Point3>,
    normals: Vec<Vec3>,
    edges: Vec<Vec3>,
}

impl From<&Boxed> for Hull {
    fn from(b: &Boxed) -> Self {
        let axes = b.axes();
        Self {
            points: b.corners().to_vec(),
            normals: axes.to_vec(),
            edges: axes.to_vec(),
        }
    }
}

impl Hull {
    /// The segment from `a` to `b`.
    fn segment(a: Point3, b: Point3) -> Self {
        Self {
            points: vec![a, b],
            normals: Vec::new(),
            edges: vec![b - a],
        }
    }

    /// Whether no axis parts `self` from `other` by more than `gap` (a negative `gap`: the
    /// two share a part more than `-gap` thick across every axis): the separating-axis test,
    /// exact for convex solids, over each face normal and each pair of edge directions.
    fn meets(&self, other: &Self, gap: f64) -> bool {
        let crossed = self
            .edges
            .iter()
            .flat_map(|a| other.edges.iter().map(move |b| a.cross(*b)));
        let span = |pts: &[Point3], d: Vec3| {
            pts.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    let s = (*p - Point3::ORIGIN).dot(d);
                    (lo.min(s), hi.max(s))
                })
        };
        !self
            .normals
            .iter()
            .chain(&other.normals)
            .copied()
            .chain(crossed)
            .filter_map(|d| d.normalized().map(Vec3::from))
            .any(|d| {
                let (a, b) = (span(&self.points, d), span(&other.points, d));
                b.0 - a.1 > gap || a.0 - b.1 > gap
            })
    }
}

/// What a pick's cut can take: a box holding all of it (its band, [`cut_band`]), which is what is
/// subtracted for it and what a protected cut is kept clear of; and convex parts holding the cut
/// between them, which tell only whether it meets a column at all: the parts of a rim's own share
/// of the ring ([`rim_cut`]), else the band.
#[derive(Debug, Clone)]
struct Cut {
    band: Boxed,
    parts: Vec<Hull>,
}

impl Cut {
    /// Whether a part of it meets `other` ([`Hull::meets`]).
    fn meets(&self, other: &Hull, gap: f64) -> bool {
        self.parts.iter().any(|h| h.meets(other, gap))
    }
}

/// A picked arc of a rim: an edge on a circle between a flat face and a cylinder along its
/// normal, or a net that is an extrusion along it ([`wall_of`]), the angles of its ends on the circle
/// and the most its cut reaches on either face.
struct Rim<'a> {
    circle: &'a scx_curve::Circle,
    span: [f64; 2],
    /// The flat face's outward normal.
    up: Vec3,
    /// Whether the flat face lies inside the circle (a bar's end), not round it (a hole's mouth).
    within: bool,
    reach: f64,
}

/// Pays for reading `e` as a [`Rim`]: one, and the points of the nets beside it, each of which
/// [`wall_of`] may walk.
///
/// # Errors
///
/// The budget exhausted and a stop.
fn pay_rim(
    body: &Brep,
    e: EdgeId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), InsertError> {
    stop.check()?;
    let nets = body.edge(e).into_iter().flat_map(scx_brep::Edge::uses);
    let points: usize = nets
        .map(|u| match u.face().surface() {
            Surface::Nurbs(n) => n.points().nrows() * n.points().ncols(),
            _ => 0,
        })
        .sum();
    Ok(budget.charge(1 + points as u64)?)
}

impl<'a> Rim<'a> {
    /// The rim `e` blended as `ask`, its wall read from a net where geometry `promotes`; `None` for
    /// any other edge and for a law.
    fn of(body: &'a Brep, e: EdgeId, ask: &BlendAsk, promotes: bool) -> Option<Self> {
        let EdgeShape::Curve {
            curve: Curve::Circle(circle),
            interval,
        } = body.edge(e)?.shape()
        else {
            return None;
        };
        let [f, g] = <[FaceId; 2]>::try_from(faces_of(body, e)).ok()?;
        let on = |flat: FaceId, wall: FaceId| {
            let up = scx_bodyq::outward_plane(body, flat).ok()?.outward;
            // (extruded along the normal from the circle, a net is the cylinder over that)
            match wall_of(body, wall, up, promotes)? {
                Wall::Cylinder { .. } | Wall::Extrusion => Some((flat, up)),
                Wall::Plane => None,
            }
        };
        let (flat, up) = on(f, g).or_else(|| on(g, f))?;
        // a face lies to the left of its loops about its normal out of the material: `up`, for a loop
        // that runs along the edge's use where that is the surface's own normal, else against it
        let used = body.edge(e)?.uses().find(|u| u.face().id() == flat)?;
        let front = used.face().shell(FaceSide::Front).region().is_solid();
        let along = (used.sense() == Sense::Forward) != front;
        let within = (Vec3::from(circle.frame().z()).dot(up) > 0.0) == along;
        // the two faces are square to each other all along the rim
        let reach = match &ask.size {
            Size::Radius(r) => r.mm(),
            Size::Law(_) => return None,
            size => {
                let [a, b] = size
                    .setbacks(e, [f, g], core::f64::consts::FRAC_PI_2)
                    .ok()??;
                a.max(b)
            }
        };
        (reach.is_finite() && reach > 0.0).then_some(Self {
            circle,
            span: [interval.evaluate(0.0), interval.evaluate(1.0)],
            up,
            within,
            reach,
        })
    }

    /// Convex parts holding the ring's cut along the arc: within the reach of the circle across
    /// the axis, and from the flat face to the reach below it, on the side of the circle that face is
    /// on (the pick is convex).
    fn parts(&self, tol: f64) -> Vec<Hull> {
        let (o, radius) = (self.circle.frame().origin(), self.circle.radius().mm());
        let [inward, outward] = if self.within {
            [self.reach, 0.0]
        } else {
            [0.0, self.reach]
        };
        let (inner, outer) = ((radius - inward - tol).max(0.0), radius + outward + tol);
        // no part of a convex pick's cut stands over its flat face, so none is in a box below it
        let down = [Vec3::ZERO, self.up * -(self.reach + tol)];
        // out from the axis at the angle `t` of the circle, `r` far
        let at = |r: f64, t: f64| (self.circle.point(t) - o) * (r / radius);
        // eighths of a turn at most, the outer arc of each held within its end tangents
        let [t0, t1] = self.span;
        let n = (1_u32..8)
            .find(|&n| (t1 - t0).abs() <= f64::from(n) * core::f64::consts::FRAC_PI_4)
            .unwrap_or(8);
        let step = (t1 - t0) / f64::from(n);
        (0..n)
            .map(|i| {
                let (a, b) = (t0 + step * f64::from(i), t0 + step * f64::from(i + 1));
                let tip = outer / scx_num::fmath::cos(0.5 * step);
                let round = [
                    at(inner, a),
                    at(outer, a),
                    at(tip, 0.5 * (a + b)),
                    at(outer, b),
                    at(inner, b),
                ];
                let mut edges: Vec<Vec3> = round
                    .iter()
                    .zip(round.iter().cycle().skip(1))
                    .map(|(&p, &q)| q - p)
                    .collect();
                let mut normals: Vec<Vec3> = edges.iter().map(|d| d.cross(self.up)).collect();
                normals.push(self.up);
                edges.push(self.up);
                let points = round
                    .iter()
                    .flat_map(|&p| down.map(|h| o + p + h))
                    .collect();
                Hull {
                    points,
                    normals,
                    edges,
                }
            })
            .collect()
    }

    /// Whether `other` runs on along the same circle past an end the two share: the circle about
    /// the same axis in the same plane, the flat on the same side of it, and the arcs' directions
    /// `leaving` that end (this one's, then the other's) opposite. The circles' own axes are read
    /// beside the faces' normals (a short arc lies within the tolerance of a face its whole circle
    /// leaves), up to sign: a circle may be stored turning either way.
    fn runs_on(&self, other: &Self, leaving: [Vec3; 2], tol: f64) -> bool {
        let (a, b) = (self.circle, other.circle);
        let radius = a.radius().mm();
        let axes: [Vec3; 2] = [a.frame().z().into(), b.frame().z().into()];
        a.frame().origin().distance(b.frame().origin()) <= tol
            && (radius - b.radius().mm()).abs() <= tol
            && self.up.dot(other.up) > 0.0
            && self.within == other.within
            && self.up.cross(other.up).length() * radius <= tol
            && axes[0].cross(axes[1]).length() * radius <= tol
            && leaving[0].dot(leaving[1]) < 0.0
    }
}

/// The cut of the picked rim `p` ([`Rim`]), where from each of its ends the rim runs on along the
/// same circle ([`Rim::runs_on`]), through arcs not picked (one the hole's seam parts off, which
/// the blend carries on along), to a pick of the same size and section or round to itself: the
/// blend is then one ring turned about the circle's axis, and this pick's share of it lies on its
/// own arc and those not picked, between the half planes from the axis through their ends. The
/// band is the box of all those arcs grown by `grow`, so it holds the share. `None` elsewhere:
/// what a cut takes past any other end is not known here.
///
/// Each edge read is paid for ([`pay_rim`]), and the picks each step of a walk looks through.
///
/// The band of three sizes about the arc's box holds much more: three walls round a hole part
/// its rim into arcs one of which never meets the wall opposite, though its band does (row
/// PF5983).
#[allow(clippy::too_many_arguments)] // the pick, its like, and what is paid
fn rim_cut(
    body: &Brep,
    p: &Pick,
    asks: &[BlendAsk],
    each: &[Pick],
    grow: f64,
    tol: f64,
    promotes: bool,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Cut>, InsertError> {
    let (Some(ask), Some([v0, v1])) = (asks.get(p.ask), ends(body, p.edge)) else {
        return Ok(None);
    };
    let mut share = vec![p.edge];
    if v0 != v1 {
        for v in [v0, v1] {
            let paid = (&mut *budget, stop);
            let Some(run) = run_to_pick(body, p, v, asks, each, tol, promotes, paid)? else {
                return Ok(None);
            };
            share.extend(run);
        }
    }
    let mut boxes = Vec::with_capacity(share.len());
    let mut parts = Vec::new();
    for e in share {
        pay_rim(body, e, (budget, stop))?;
        let held = body.edge(e).and_then(|e| e.bounding_box()?.expanded(grow));
        let (Some(held), Some(rim)) = (held, Rim::of(body, e, ask, promotes)) else {
            return Ok(None);
        };
        boxes.push(held);
        parts.extend(rim.parts(tol));
    }
    let all = Extent3d::hull(boxes.iter().flat_map(Extent3d::corners));
    let band = all.and_then(|all| Boxed::world(&all));
    Ok(band.map(|band| Cut { band, parts }))
}

/// The arcs not picked on the circle of the picked rim `p` from its end `v` to the next pick of
/// its size and section, or round to `p` itself; `None` where the walk ends at anything else.
#[allow(clippy::too_many_arguments)] // as [`rim_cut`]'s
fn run_to_pick(
    body: &Brep,
    p: &Pick,
    mut v: VertexId,
    asks: &[BlendAsk],
    each: &[Pick],
    tol: f64,
    promotes: bool,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    pay_rim(body, p.edge, (budget, stop))?;
    let Some(ask) = asks.get(p.ask) else {
        return Ok(None);
    };
    let Some(rim) = Rim::of(body, p.edge, ask, promotes) else {
        return Ok(None);
    };
    let (mut from, mut passed) = (p.edge, Vec::new());
    // no walk is longer than the edges
    for _ in 0..body.edges().count() {
        let (Some(back), Some(at)) = (leaving(body, from, v), body.vertex(v)) else {
            return Ok(None);
        };
        let mut on = None;
        for e in at.edges().map(scx_brep::Edge::id).filter(|&e| e != from) {
            pay_rim(body, e, (budget, stop))?;
            let along = Rim::of(body, e, ask, promotes)
                .zip(leaving(body, e, v))
                .is_some_and(|(r, out)| rim.runs_on(&r, [back, out], tol));
            if along && on.replace(e).is_some() {
                return Ok(None);
            }
        }
        let Some(e) = on else { return Ok(None) };
        if e == p.edge {
            return Ok(Some(passed));
        }
        budget.charge(each.len() as u64)?;
        if let Some(q) = each.iter().find(|q| q.edge == e) {
            let same = asks.get(q.ask);
            let same = same.is_some_and(|o| o.size == ask.size && o.section == ask.section);
            return Ok(same.then_some(passed));
        }
        passed.push(e);
        let Some([a, b]) = ends(body, e) else {
            return Ok(None);
        };
        v = if a == v { b } else { a };
        from = e;
    }
    Ok(None)
}

/// A pick's band: the box holding its cut (`cut_reach` and the tolerance past its edge), in
/// the frame of its edge where the edge is straight between planes (along it, across it in
/// its first face and square to both), else the world's.
fn band_of(body: &Brep, p: &Pick, section: Option<&(Wedge, [f64; 2])>, grow: f64) -> Option<Boxed> {
    if let Some((w, _)) = section {
        let (len, t) = (w.end - w.start).length_and_unit()?;
        let t: Vec3 = t.into();
        let frame = Frame::new(w.start, t, w.into[0] - t * w.into[0].dot(t))?;
        return Some(Boxed {
            frame,
            lo: Point3::new(-grow, -grow, -grow),
            hi: Point3::new(grow, grow, len + grow),
        });
    }
    Boxed::world(&body.edge(p.edge)?.bounding_box()?.expanded(grow)?)
}

/// How far along its edge the cut of section `(w, backs)` reaches past the edge's end at
/// vertex `v` (`base` its point, `t` the edge's unit direction from start to end): the end
/// face's plane height over the section triangle, affine on it, so taken at its three
/// corners (t2's 1218zzEQ: an oblique end carries the cut past the edge's end). Read only
/// where the end is known to trim the whole section: no other picked edge at `v`, one face
/// at `v` besides the edge's two, a plane bounded by one convex loop of lines, and each
/// corner's image on the plane on that loop (the image triangle then lies in the face).
/// `None` otherwise.
fn end_reach(
    body: &Brep,
    w: &Wedge,
    backs: [f64; 2],
    v: VertexId,
    base: Point3,
    t: Vec3,
    picked: &[EdgeId],
    tol: f64,
) -> Option<[f64; 2]> {
    let vx = body.vertex(v)?;
    if vx
        .edges()
        .any(|e| e.id() != w.edge && picked.contains(&e.id()))
    {
        return None;
    }
    let ends: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| !w.faces.contains(f))
        .collect();
    let [end] = ends.as_slice() else {
        return None;
    };
    let plane = scx_bodyq::outward_plane(body, *end).ok()?;
    let (o, n) = (plane.point, plane.outward);
    let d = n.dot(t);
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    // the loop's segments, each a line
    let face = body.face(*end)?;
    if face.loops().count() != 1 {
        return None;
    }
    let mut segs = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let e = u.edge();
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = e.shape()
        else {
            return None;
        };
        segs.push((
            edge_point(body, e.id(), 0.0)?,
            edge_point(body, e.id(), 1.0)?,
        ));
    }
    // convex: every end of the loop on the face's side of each segment's line
    let pts: Vec<Point3> = segs.iter().flat_map(|&(a, b)| [a, b]).collect();
    for &(a, b) in &segs {
        let side = |p: Point3| (b - a).cross(p - a).dot(n);
        let (lo, hi) = pts.iter().fold((0.0_f64, 0.0_f64), |(lo, hi), &p| {
            let s = side(p);
            (lo.min(s), hi.max(s))
        });
        let len = (b - a).length();
        if lo < -tol * len && hi > tol * len {
            return None;
        }
    }
    let on_loop = |x: Point3| {
        segs.iter()
            .any(|&(a, b)| scx_num::line::distance_to_segment(x, a, b) <= tol)
    };
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for q in [Vec3::ZERO, w.into[0] * backs[0], w.into[1] * backs[1]] {
        let h = n.dot(o - (base + q)) / d;
        if !h.is_finite() || !on_loop(base + q + t * h) {
            return None;
        }
        out = [out[0].min(h), out[1].max(h)];
    }
    Some(out)
}

/// A pick's band for what its cut can take (t2's 1218zzEQ): the band `band` in its edge's
/// frame (`section` some) with its span along the edge carried to the cut's own reach at each
/// end, [`end_reach`] where the end is known to trim the section, else through the part's
/// whole extent along the edge (the cut lies in the part), and `grow` past that. A band in
/// the world's frame (a curved edge, a law) is kept as it is. Never shorter than `band`; the
/// contact decision ([`band_of`]) does not read it.
fn cut_band(
    body: &Brep,
    band: Boxed,
    section: Option<&(Wedge, [f64; 2])>,
    grow: f64,
    picked: &[EdgeId],
    tol: f64,
) -> Option<Boxed> {
    let Some((w, backs)) = section else {
        return Some(band);
    };
    let (len, t) = (w.end - w.start).length_and_unit()?;
    let t: Vec3 = t.into();
    let along = body.bounding_box()?.corners().map(|c| (c - w.start).dot(t));
    let whole = [
        along.iter().copied().fold(f64::INFINITY, f64::min),
        along.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    ];
    let lo = end_reach(body, w, *backs, w.vertices[0], w.start, t, picked, tol)
        .map_or(whole[0], |r| r[0]);
    let hi = end_reach(body, w, *backs, w.vertices[1], w.end, t, picked, tol)
        .map_or(whole[1], |r| len + r[1]);
    let mut out = band;
    out.lo.z = out.lo.z.min(lo - grow);
    out.hi.z = out.hi.z.max(hi + grow);
    Some(out)
}

/// A foot's hull: its segment where it is a line, else its world box.
fn foot_hull(body: &Brep, g: EdgeId) -> Option<Hull> {
    let edge = body.edge(g)?;
    if let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    {
        return Some(Hull::segment(
            edge_point(body, g, 0.0)?,
            edge_point(body, g, 1.0)?,
        ));
    }
    Some(Hull::from(&Boxed::world(&edge.bounding_box()?)?))
}

/// The walls `column` carries on: each face across one of its feet from its face.
fn walls_of(body: &Brep, column: &WallColumn) -> Vec<FaceId> {
    let mut walls: Vec<FaceId> = Vec::new();
    for &g in &column.feet {
        for w in faces_of(body, g) {
            if w != column.face && !walls.contains(&w) {
                walls.push(w);
            }
        }
    }
    walls
}

/// The most a point on the cone of `b`, at a height within `a`'s span, lies off the cone of `a`
/// across `a`'s axis: the axes' offset and tilt and the radii's difference together.
///
/// Take the point at height `h` on `a`'s axis `x`, a distance `s` from it. `b`'s radius at the
/// point is its distance from `b`'s axis. That distance is within `d(x) + s sin^2` of `s`, for
/// `d(x)` the distance of `x` from `b`'s axis and `sin` the axes' angle's sine; that radius is
/// within `s sin |k|` of `b`'s at `x`, for `b`'s slope `k`. So `s` is within `E + s K` of `a`'s
/// radius, with `E` the sum of `d(x)` and the radii's difference at `x` (convex in `h`: greatest
/// at an end of the span) and `K = sin (|k| + sin)`.
fn departs(a: &Carried, b: &Carried) -> f64 {
    let ((oa, da), (ob, db)) = (a.axis(), b.axis());
    let tilt = da.cross(db).length();
    let (mut ends, mut wide) = (0.0_f64, 0.0_f64);
    for h in a.span {
        let off = oa + da * h - ob;
        let along = off.dot(db);
        let radius = a.radius_at(h);
        ends = ends.max((off - db * along).length() + (radius - b.radius_at(along)).abs());
        wide = wide.max(radius.abs());
    }
    let turned = tilt * (b.cone.slope().abs() + tilt);
    if turned < 1.0 {
        ends + turned * (wide + ends) / (1.0 - turned)
    } else {
        f64::INFINITY
    }
}

/// Whether `a` and `b` are one cone over `a`'s span, their material on one side of it: nowhere
/// more than `tol` apart ([`departs`]; t2's 1218zzDN: a cone split into two faces, one under
/// each pick, is one wall carried on).
fn one_cone(a: &Carried, b: &Carried, tol: f64) -> bool {
    a.inside == b.inside && departs(a, b) <= tol
}

/// Whether columns `a` and `b` carry on one wall: a wall face of both, or one cone.
fn one_wall(body: &Brep, a: &WallColumn, b: &WallColumn) -> bool {
    let wb = walls_of(body, b);
    if walls_of(body, a).iter().any(|w| wb.contains(w)) {
        return true;
    }
    match (&a.carried, &b.carried) {
        (Some(x), Some(y)) => one_cone(x, y, a.tolerance.max(b.tolerance)),
        _ => false,
    }
}

/// `solid` (within `at`) less the bands `others` that meet it: what a column gives back
/// without another pick's cut (t2's 1218zzCP). `None`, the route not taken, where a band
/// `protected` shares the part of `solid` an other band meets (the two cuts not told apart
/// there: the two bands meet, and their world boxes and `at`'s share a part), or a Boolean
/// refuses.
///
/// # Errors
///
/// A spent budget or a stop.
fn less_others(
    solid: Brep,
    at: &Boxed,
    others: &[Cut],
    protected: &[Cut],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let (Some(at_box), at_hull) = (at.extent(), Hull::from(at)) else {
        return Ok(None);
    };
    let mut out = solid;
    for q in others {
        if !q.meets(&at_hull, -tol) {
            continue;
        }
        let taken = Hull::from(&q.band);
        let Some(qb) = q.band.extent() else {
            return Ok(None);
        };
        for p in protected {
            let Some(pb) = p.band.extent() else {
                return Ok(None);
            };
            // the box is what is taken away, not the cut's own parts
            if Hull::from(&p.band).meets(&taken, -tol) && overlap(&[pb, qb, at_box], tol) {
                return Ok(None);
            }
        }
        let Some(other) = q.band.solid(cx)? else {
            return Ok(None);
        };
        let Some(cut) = op(&out, &other, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        out = cut.body;
    }
    Ok(Some(out))
}

/// The solid of the wall `c` within `column`'s box (its outline over `[-above, below]`): the
/// box intersected with the cone's solid over the wall face's span (material inside), or
/// the box within that span less it (material outside). `None` where a maker refuses.
///
/// # Errors
///
/// A spent budget or a stop.
fn carried_solid(
    column: &WallColumn,
    c: &Carried,
    cx: &mut Cx<'_>,
) -> Result<Option<Gave>, InsertError> {
    let Some(boxed) = prism(
        &column.frame,
        column.outer.clone(),
        Vec::new(),
        [-column.above, column.below],
        cx,
    )?
    else {
        return Ok(None);
    };
    let (o, a) = c.axis();
    let [h0, h1] = c.span;
    // the frame across the axis toward the column's x, else its y (t2's 1218zzCP: the
    // column's x may run along the axis)
    let hints = [column.frame.x().into(), column.frame.y().into()];
    let Some(base) = Frame::toward_first(o + a * h0, a, &hints) else {
        return Ok(None);
    };
    let height = Length::from_mm(h1 - h0);
    let floor = cx.doc.resolution().zone();
    // a radius at the apex is exactly zero (the maker takes zero exactly, or a size)
    let radius = |h: f64| {
        let r = c.radius_at(h);
        Length::from_mm(if r <= floor.mm() { 0.0 } else { r })
    };
    let made = |radii: [Length; 2], cx: &mut Cx<'_>| match scx_make::cone(&base, radii, height, cx)
    {
        Ok(m) => Ok(Some(m.body)),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    };
    let Some(cone) = made([radius(h0), radius(h1)], cx)? else {
        return Ok(None);
    };
    if c.inside {
        return Ok(Some(given(op(&boxed, &cone, BooleanOp::Intersect, cx)?)));
    }
    // the span's slab: a cylinder about the axis wider than the box
    let Some(bb) = boxed.bounding_box() else {
        return Ok(None);
    };
    let wide = bb
        .corners()
        .iter()
        .map(|p| {
            let d = *p - o;
            (d - a * d.dot(a)).length()
        })
        .fold(0.0_f64, f64::max)
        + column.above;
    let Some(slab) = made([Length::from_mm(wide), Length::from_mm(wide)], cx)? else {
        return Ok(None);
    };
    let Some(within) = op(&boxed, &slab, BooleanOp::Intersect, cx)? else {
        return Ok(None);
    };
    Ok(Some(given(op(
        &within.body,
        &cone,
        BooleanOp::Subtract,
        cx,
    )?)))
}

/// The warnings that a blend runs on past an end of its picked edge by more than `tol`, to the
/// walls of the columns that stand there: one each end, the farthest of its faces, with no
/// distance where that of one is not established.
fn ran_past(body: &Brep, columns: &[WallColumn], tol: f64) -> Vec<Warning> {
    let mut found: BTreeMap<(EdgeId, VertexId), Option<f64>> = BTreeMap::new();
    for end in columns.iter().flat_map(|c| &c.ends) {
        let Some(at) = end_vertex(body, end) else {
            continue;
        };
        if end.ran.is_none_or(|by| by > tol) {
            let by = found.entry((end.pick, at)).or_insert(Some(0.0));
            *by = by.zip(end.ran).map(|(a, b)| a.max(b));
        }
    }
    found
        .into_iter()
        .map(|((edge, end), by)| Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::BlendRanPastEnd {
                end,
                by: by.map(Mm::new),
            },
        })
        .collect()
}

/// The end of its pick the wall `end` ends.
fn end_vertex(body: &Brep, end: &EndWall) -> Option<VertexId> {
    let near = |v: &VertexId| {
        let at = body.vertex(*v).map(scx_brep::Vertex::point);
        at.map_or(f64::INFINITY, |p| (p - end.beyond.0).length())
    };
    let ends = ends(body, end.pick).into_iter().flatten();
    ends.min_by(|a, b| near(a).total_cmp(&near(b)))
}

/// How [`blend_into_walls`] is reached.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Route<'a> {
    /// The pin's own retry after the blend's refusal (the pin's `blend_into_walls`, #3466):
    /// each face made owes [`Owed::PinRetry`] (RD row of PF5313).
    PinRetry,
    /// Chosen before the blend, for an end beside a post that widens upwards ([`past_widening`], row PF13233).
    Widens,
    /// The route chosen from the judgement before any overflow is built: a chamfer whose
    /// band holds a wall's foot under [`WallFoot::Stop`] (row PF5612, Brett D69), for the
    /// contact the judgement found ([`Reached`]), the first, and those of the request's other
    /// edges. The pin does not judge chords so; it builds
    /// them by its cliff overflow, which is [`WallFoot::CutUnder`]'s.
    Chosen(&'a [Reached]),
    /// The walls behind the ends asked to run on over an opening (row PF11166, Brett D193), by the feet the
    /// opening was read to go on to: those walls alone. Every other end is blended on the part without them
    /// by all the routes a blend of its own takes, so its cut is what its own rule gives it.
    Over(&'a [Reached]),
}

impl<'a> Route<'a> {
    /// The contacts it was chosen for.
    const fn reached(self) -> &'a [Reached] {
        match self {
            Self::Chosen(all) | Self::Over(all) => all,
            Self::PinRetry | Self::Widens => &[],
        }
    }
}

/// The convex blend `asks` (no turn rules; every section and size, each ask its own, row
/// PF5612: the pin's takes one equal chamfer or constant round, without setbacks; each ask,
/// setback and corner style is carried onto the part without the walls by [`carried`]) refused
/// as running into a wall standing on a face beside it, or judged into it under
/// [`WallFoot::Stop`], built as the module says (the pin's `blend_into_walls`). `None`, the refusal standing, where no wall is
/// planned, a step gives nothing, the edges are not found again without the walls, or the
/// blend there is refused.
///
/// `at_end`: the corner a blend was refused at, rather than as running into a wall (the pin's
/// `leaning_only`): built only where the foot of a planned wall that leans ([`Leaning`], row
/// PF6516) leaves a picked edge of its face there.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn blend_into_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: Route<'_>,
    at_end: Option<VertexId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // the faces read as planes here, NURBS ones too (row PF6951): put on their planes first,
    // decided from the faces up front, as [`crate::carry_on::carry_on`] does, since the walls'
    // columns have sides on them
    // perf: PF6951: proves each NURBS face about the edges' faces a plane or not, only after the
    // blend is refused into a wall or judged into it
    let since = cx.scratch.charged();
    let edges = asks.iter().flat_map(|a| a.edges.iter().copied());
    let mut budget = cx.budget();
    let with = crate::flat::wall_flats(body, edges, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    let with = with?;
    if with.is_empty() {
        return into_walls(body, asks, opts, (route, at_end), since, cx);
    }
    let Some(vertex) = asks
        .iter()
        .flat_map(|a| &a.edges)
        .find_map(|&e| body.edge(e).map(|e| e.start().id()))
    else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx().mm();
    let (flat, first) = match crate::flat::flatten(body, &with, tol, cx) {
        Ok(flat) => flat,
        Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
            return Ok(None);
        }
        Err(cause) => return Err(InsertError::Flatten { vertex, cause }),
    };
    let Some(Blended {
        done,
        made,
        corners,
        ends: _,
    }) = into_walls(&flat, asks, opts, (route, at_end), since, cx)?
    else {
        return Ok(None);
    };
    let corners = crate::made_corner::traced(corners, &first);
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok(Some(Blended::new(
        Done::new(done.body, changes, done.report),
        made,
        corners,
    )))
}

/// The end beside a post that widens upwards, where a pick of `asks` ends at the foot of its cone
/// ([`run_into::beside_widening`]). `None` where no pick does, or a blend may cut under the walls
/// ([`WallFoot::CutUnder`]). Paid from `left`, and noted in the scratch.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13233: the edges at each pick's ends are read; where a net stands there, whether it is a cone
pub(crate) fn widening(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<run_into::Widening>, InsertError> {
    if opts.wall_foot != WallFoot::Stop {
        return Ok(None);
    }
    let before = left.used();
    let found = run_into::beside_widening(body, asks, left, cx);
    cx.scratch.note_charged(left.used().saturating_sub(before));
    found
}

/// The blend `asks` with an end `at` a post that widens upwards ([`widening`]): it ends on the cone, carried on down.
///
/// The route is chosen before the blend, for the blend's own corner there builds a body with a fin that every check
/// passes. A cone stored as a net has edges that are not carried on, so there it is refused.
///
/// # Errors
///
/// [`InsertError::IntoMaterial`] where that route gives nothing; a spent budget or a stop.
pub(crate) fn past_widening(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (edge, across, face, net): run_into::Widening,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let made = if net {
        None
    } else {
        blend_into_walls(body, asks, opts, Route::Widens, None, cx)?
    };
    made.ok_or(InsertError::IntoMaterial { edge, across, face })
}

/// [`blend_into_walls`] on a body whose faces are read as they are: every pick at once
/// ([`all_into_walls`]), and where that gives nothing, the picks standing low on a wall's side
/// blended first (row PF6819). A run-on over an opening has for each what is left of the budget of the
/// route begun at `since`.
fn into_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: (Route<'_>, Option<VertexId>),
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let over = matches!(route.0, Route::Over(_));
    let all = |stand: bool, cx: &mut Cx<'_>| {
        let made = |cx: &mut Cx<'_>| all_into_walls(body, asks, opts, route, stand, cx);
        if over {
            let stated = |m: &Option<Blended>| m.as_ref().map_or(0, |m| m.done.report.work);
            crate::straight_on::noted(since, cx, made, stated)
        } else {
            made(cx)
        }
    };
    if let Some(made) = all(false, cx)? {
        return Ok(Some(made));
    }
    // perf: PF6819: only where the route gives nothing and more than one edge is picked: the
    // walls planned once more; where a pick stands so, its own blend, then the others'
    if asks.iter().map(|a| a.edges.len()).sum::<usize>() < 2 {
        return Ok(None);
    }
    all(true, cx)
}

/// `e`, a blend's failure within the route: `Ok` where it is a refusal or a case not supported,
/// the route then giving nothing; a stop or a spent budget is the route's own cause, and a defect
/// is its answer as `named` says it, whatever holds it inside.
///
/// # Errors
///
/// Any failure but those two kinds.
fn gave_nothing(
    e: InsertError,
    named: impl FnOnce(InsertError) -> InsertError,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    match e.kind() {
        _ if e.end_unread() => Err(named(e)),
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(()),
        ErrorKind::Defect => Err(named(e)),
        kind => Err(match e {
            e @ (InsertError::Exhausted(_) | InsertError::Stopped) => e,
            _ => stopped(kind, cx),
        }),
    }
}

/// The room past each end of a pick on `column`'s face whose end face stands on a wall of the column
/// (an arm that ends over the lower hub it runs into), where the column has a round wall: the
/// half-space on the end face's outer side (row PF12540).
///
/// There the wall runs on under the end and past it, flush with the face once the box below is
/// gone, and a blend deeper than the end is high would run on along it to where the round wall
/// turns away, no end of its own. A flat wall's far end is one, and the blend runs out there.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn walls_past_ends(
    body: &Brep,
    column: &WallColumn,
    picked: &[EdgeId],
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Vec<Leaning>, InsertError> {
    if column.leaning.as_ref().is_none_or(|l| l.round.is_empty()) {
        return Ok(Vec::new());
    }
    let mut budget = cx.budget();
    let read = past_ends_read(
        body,
        (column.face, &column.feet),
        picked,
        tolerance,
        &mut budget,
        cx,
    );
    cx.scratch.note_charged(budget.uncounted());
    read
}

/// [`walls_past_ends`] of a column with a round wall, by its face and its feet: every edge at a pick's end, and every edge
/// round an end face with the faces on it, is paid as it is looked at.
///
/// # Errors
///
/// As [`walls_past_ends`].
fn past_ends_read(
    body: &Brep,
    (face, column_feet): (FaceId, &[EdgeId]),
    picked: &[EdgeId],
    tolerance: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Leaning>, InsertError> {
    let mut feet = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for &g in column_feet {
        opening::pay(budget, cx.stop)?;
        feet.insert(g);
        walls.extend(faces_of(body, g).into_iter().filter(|w| *w != face));
    }
    // whether each end face read stands on a wall of the column
    let mut stands: BTreeMap<FaceId, bool> = BTreeMap::new();
    let mut out: Vec<Leaning> = Vec::new();
    for &q in picked {
        opening::pay(budget, cx.stop)?;
        let sides = faces_of(body, q);
        if !sides.contains(&face) {
            continue;
        }
        for v in ends(body, q).into_iter().flatten() {
            let Some(at) = body.vertex(v) else {
                continue;
            };
            let mut there = BTreeSet::new();
            let mut foot = false;
            for e in at.edges() {
                opening::pay(budget, cx.stop)?;
                foot |= feet.contains(&e.id());
                there.extend(e.fins().map(|f| f.face).filter(|f| !sides.contains(f)));
            }
            // one flat end face, and no foot of the column's at the vertex
            let (Some(&end), 1, false) = (there.first(), there.len(), foot) else {
                continue;
            };
            let Ok(plane) = scx_bodyq::outward_plane(body, end) else {
                continue;
            };
            let on_wall = if let Some(&known) = stands.get(&end) {
                known
            } else {
                let mut found = false;
                for u in body.face(end).into_iter().flat_map(scx_brep::Face::uses) {
                    opening::pay(budget, cx.stop)?;
                    let g = u.edge();
                    if !g.fins().any(|f| walls.contains(&f.face)) {
                        continue;
                    }
                    if concave_edge(body, g.id(), tolerance, budget, cx)? == Some(true) {
                        found = true;
                        break;
                    }
                }
                stands.insert(end, found);
                found
            };
            if on_wall {
                out.push(Leaning {
                    walls: vec![(at.point(), plane.outward)],
                    round: Vec::new(),
                    rounds: Vec::new(),
                    convex: true,
                    until: None,
                    holds_all: false,
                });
            }
        }
    }
    Ok(out)
}

/// The picks into the walls of one plan. `stand`: only where picks stand low on a wall's side,
/// over the box below and too near the face to leave a box under them (a low step, its top edge
/// picked too, row PF6819): those are blended first on the part as drawn, each pick cut as it is
/// alone, and the others into the walls as the part was drawn, whatever the first took of them.
fn all_into_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (route, at_end): (Route<'_>, Option<VertexId>),
    stand: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let since = cx.scratch.charged();
    if !opts.edge_turns.is_empty() {
        return Ok(None);
    }
    // every convex section, each ask its own size (row PF5612): the largest reach bounds
    // the walls' search
    let Some(each) = picks(asks) else {
        return Ok(None);
    };
    let size = each.iter().map(|p| p.reach).fold(0.0_f64, f64::max);
    if !(size.is_finite() && size > 0.0) {
        return Ok(None);
    }
    let picked: Vec<EdgeId> = each.iter().map(|p| p.edge).collect();
    // convex edges only: a blend that adds material is the overflow's, not this
    for p in &each {
        let mut budget = cx.budget();
        let concave = concave_edge(body, p.edge, p.reach, &mut budget, cx);
        cx.scratch.note_charged(budget.uncounted());
        if concave? != Some(false) {
            return Ok(None);
        }
    }
    // a wall carried on as its own solid (a cone's) only for a chamfer judged into it under
    // [`WallFoot::Stop`] (row PF5612): the pin's retry after a round's refusal plans the walls
    // it plans (a round into a leaning boss stays the pin's refusal naming its fit)
    // but where a picked edge ends at the foot of a cone that widens, which the blend runs on into (row PF13233)
    let carry = match opts.wall_foot {
        WallFoot::Stop if route == Route::PinRetry => Cones::None,
        WallFoot::Stop if route == Route::Widens => Cones::AtEnds,
        WallFoot::Stop => Cones::Every,
        _ => Cones::None,
    };
    let judged = route.reached();
    let over = matches!(route, Route::Over(_));
    let pick_at: BTreeMap<EdgeId, &Pick> = each.iter().map(|p| (p.edge, p)).collect();
    // how deep a pick's blend is on the face `f` of its edge, read only where a wall ends the
    // pick: a chamfer of two distances by the one there
    let deep = |e: EdgeId, f: FaceId, cx: &mut Cx<'_>| -> Result<Deep, InsertError> {
        // (no edge is asked twice: [`picks`])
        let Some(&p) = pick_at.get(&e) else {
            return Ok(Deep::Within(REACH * size));
        };
        let section = match asks.get(p.ask) {
            Some(ask) => section_of(body, p, ask, cx)?,
            None => None,
        };
        let there = section.as_ref().and_then(|(w, backs)| {
            let i = w.faces.iter().position(|&x| x == f)?;
            backs.get(i).copied()
        });
        let within = || Deep::Within(cut_reach(p, section.as_ref()));
        Ok(there.map_or_else(within, Deep::Setback))
    };
    // the ends that the blend alone would stop on their front's plane do so here too (#4657); beside a run-on they
    // are blended by their own routes
    let fronts = if over {
        fronts::Fronts::new()
    } else {
        let mut budget = cx.budget();
        let read = fronts::stopping(body, (asks, opts), &each, &mut budget, cx);
        cx.scratch.note_charged(budget.uncounted());
        read?
    };
    let known = (judged, &fronts);
    let mut columns = plan(body, &picked, (opts, size, carry, stand), known, deep, cx)?;
    if over {
        let [mine, others] = reading(since, cx, |b, cx| {
            other_ends::taken_away(body, columns, judged, (b, cx.stop))
        })?;
        let sides = (&mine[..], &others[..]);
        if let Some((edge, vertex)) =
            other_ends::takes_other_end(body, &picked, opts, sides, &deep, since, cx)?
        {
            return Err(InsertError::RunOn {
                edge,
                vertex,
                why: RunOnWhy::TakesOtherEnd,
            });
        }
        columns = mine;
    }
    let meets_end = |c: &WallColumn, v: VertexId| {
        let ends_there = |e: &EdgeId| ends(body, *e).is_some_and(|vs| vs.contains(&v));
        c.leaning.is_some()
            && c.feet.iter().any(ends_there)
            && picked
                .iter()
                .any(|e| ends_there(e) && faces_of(body, *e).contains(&c.face))
    };
    let serves = |c: &WallColumn| match route {
        // the refused contact is the first of them
        Route::Chosen(all) | Route::Over(all) => all
            .first()
            .is_some_and(|r| c.face == r.side && c.feet.contains(&r.foot)),
        Route::PinRetry | Route::Widens => at_end.is_none_or(|v| meets_end(c, v)),
    };
    let mut stood: Vec<EdgeId> = Vec::new();
    let mut competed = false;
    if stand {
        // the picks on `c`'s own face the blend into its wall is of
        let on = |c: &WallColumn, stood: &[EdgeId]| -> Vec<EdgeId> {
            let mine = |q: &&EdgeId| !stood.contains(q) && faces_of(body, **q).contains(&c.face);
            picked.iter().filter(mine).copied().collect()
        };
        // the refused contact's columns first. Either face at a concave foot may be the wall over
        // the other, and each pick is cut as it is alone on the part as drawn, whichever columns
        // are taken; but only a face whose pick's blend reaches the foot has a contact there. So
        // the one whose own pick stands nearest the foot for its reach goes first, equal ones in
        // the order of their faces: never the order of the picks
        let (first, others): (Vec<_>, Vec<_>) = columns.into_iter().partition(serves);
        let mut order = Vec::with_capacity(first.len() + others.len());
        for (rank, group) in [first, others].into_iter().enumerate() {
            let alone = group.len() < 2;
            competed |= !alone;
            for c in group {
                let mut near = f64::INFINITY;
                // perf: PF6819: read only where columns compete: 17 inversions of each foot on
                // each pick of its face, and the proof that no place between them is nearer
                for p in each.iter().filter(|_| !alone) {
                    if faces_of(body, p.edge).contains(&c.face) {
                        let fine = p.reach * NEAR_FINE;
                        near = near.min(near_run(body, &c.feet, &[p.edge], fine, cx)? / p.reach);
                    }
                }
                order.push((rank, near, c));
            }
        }
        order.sort_by(|(i, a, c), (j, b, d)| {
            i.cmp(j)
                .then(a.total_cmp(b))
                .then_with(|| c.face.cmp(&d.face))
                .then_with(|| c.feet.cmp(&d.feet))
        });
        // the pick whose contact was judged is one blended into the walls, never one that stands
        let reached = match route {
            Route::Chosen(all) | Route::Over(all) => all.first().map(|r| r.pick),
            Route::PinRetry | Route::Widens => None,
        };
        columns = Vec::new();
        // a column whose standing picks another taken one blends into its own wall, or whose own
        // picks stand on another's, is left out
        for (_, _, c) in order {
            let mut with = stood.clone();
            with.extend(c.standing.iter().filter(|q| !stood.contains(q)));
            if reached.is_none_or(|r| !with.contains(&r))
                && !on(&c, &with).is_empty()
                && columns.iter().all(|x| !on(x, &with).is_empty())
            {
                stood = with;
                columns.push(c);
            }
        }
        if stood.is_empty() || !columns.iter().any(serves) {
            return Ok(None);
        }
    }
    if at_end.is_some_and(|v| !columns.iter().any(|c| meets_end(c, v))) {
        return Ok(None);
    }
    if columns.is_empty() {
        return Ok(None);
    }
    // a law runs from its edge's one end to the other: with the wall that ends the edge taken away
    // the edge runs on past it, and the law over a longer edge is another one. Read before any
    // Boolean, for nothing after it could build
    let by_law = |e: EdgeId| {
        let mut on = each.iter().filter(|p| p.edge == e);
        on.any(|p| matches!(asks.get(p.ask), Some(a) if matches!(a.size, Size::Law(_))))
    };
    if columns.iter().flat_map(|c| &c.ends).any(|w| by_law(w.pick)) {
        return Ok(None);
    }
    // the construction for every judged contact, a later pick's too: a column built on the reached
    // side from a run holding the reached foot, for a pick on that side; else the contact has no
    // construction (t2's 1218zzAE (2): never another route's cut under the foot)
    // (a pick that stands is blended first, by the routes a blend of its own takes)
    let blended_here = judged.iter().filter(|r| !stood.contains(&r.pick));
    let built = if over {
        reading(since, cx, |b, cx| {
            other_ends::all_built(body, &columns, blended_here, (b, cx.stop))
        })?
    } else {
        other_ends::all_built(
            body,
            &columns,
            blended_here,
            (&mut Budget::unlimited(), cx.stop),
        )?
    };
    if !built {
        return Ok(None);
    }
    // another solid in a column is cut out with the wall and joined back with it, made anew: set
    // aside instead (row PF9243)
    let boxes: Vec<Option<Extent3d>> = columns
        .iter()
        .flat_map(|c| {
            [
                (&c.outer, [-c.above, c.below]),
                (&c.below_outline, [0.0, c.below]),
            ]
            .map(|(outline, span)| {
                let at = Boxed::of_outline(&c.frame, outline, span)?;
                Extent3d::hull(at.corners())
            })
        })
        .collect();
    let set_aside = crate::set_aside::around(body, &picked, &boxes, false, cx, |part, cx| {
        all_into_walls(part, asks, opts, (route, at_end), stand, cx)
    })?;
    if let Some(made) = set_aside {
        return Ok(made);
    }
    // the standing picks' blend, by every route a blend of its own takes (a low step's top
    // chamfer reaches the slab before it and stops on that), and what is left to blend into the
    // walls on it
    let asked = asks;
    let (mut start, mut cuts, mut stood_faces, mut work) = (None, None, Vec::new(), 0);
    let mut rest = None;
    if !stood.is_empty() {
        let (Some((first, first_opts)), Some(others)) = (
            asks_of(body, asks, opts, &stood, true),
            asks_of(body, asks, opts, &stood, false),
        ) else {
            return Ok(None);
        };
        let first = crate::insert::blend_given(body, &first, &first_opts, cx);
        #[cfg(test)]
        let first = tests::injected(first, cx.stop);
        let Blended { done, made, .. } = match first {
            Ok(done) => done,
            // on the part as drawn: what it names are the caller's
            Err(e) => return gave_nothing(e, |e| e, cx).map(|()| None),
        };
        work = done.report.work;
        (start, cuts, stood_faces) = (Some(done.body), Some(done.changes), made);
        rest = Some(others);
    }
    let (asks, opts) = rest
        .as_ref()
        .map_or((asks, opts), |(a, o)| (a.as_slice(), o));
    let start = start.as_ref().unwrap_or(body);
    let Some(each) = picks(asks) else {
        return Ok(None);
    };
    let picked: Vec<EdgeId> = each.iter().map(|p| p.edge).collect();
    // each pick's band: its edge's box (in the edge's own frame where it is straight between
    // planes, t2's 1218zzDN) grown by how far its cut reaches, which holds its cut (t2's
    // 1218zzCP: a column must not give back what another pick's cut takes)
    let tolerance = columns.iter().map(|c| c.tolerance).fold(0.0_f64, f64::max);
    let mut bands = Vec::with_capacity(each.len());
    let mut sections = Vec::with_capacity(each.len());
    // what each cut can take, for every read that can let material back (t2's 1218zzEQ);
    // `bands` stays the contact decision's
    let mut cut_bands = Vec::with_capacity(each.len());
    for p in &each {
        let Some(ask) = asks.get(p.ask) else {
            return Ok(None);
        };
        let section = section_of(body, p, ask, cx)?;
        let reach = cut_reach(p, section.as_ref());
        let Some(band) = band_of(body, p, section.as_ref(), reach + tolerance) else {
            return Ok(None);
        };
        let Some(cut) = cut_band(
            body,
            band,
            section.as_ref(),
            reach + tolerance,
            &picked,
            tolerance,
        ) else {
            return Ok(None);
        };
        // perf: PF5983: on this route only: a walk of each picked rim's circle, and up to eight
        // separating-axis tests where a pick's band had one
        let promotes = cx.promotes();
        let grow = reach + tolerance;
        let rim = reading(since, cx, |b, cx| {
            let paid = (b, cx.stop);
            rim_cut(body, p, asks, &each, grow, tolerance, promotes, paid)
        })?;
        cut_bands.push(rim.unwrap_or_else(|| Cut {
            band: cut,
            parts: vec![Hull::from(&cut)],
        }));
        sections.push(section);
        bands.push(band);
    }
    let cuts_of = each.iter().zip(&sections);
    let reaches: Vec<f64> = cuts_of.map(|(p, s)| cut_reach(p, s.as_ref())).collect();
    // where the wall over a face stands alone, the blend runs on into it (row PF13029)
    // perf: PF13029: at such an end one Boolean and one reading of the part's edges near the face for each of up to
    // three lengths it runs on, then one to take away and one to give back what stands before the pick's side
    let (mut runs, mut into_work) = (Vec::new(), 0);
    if opts.wall_foot == WallFoot::Stop {
        let asked = (opts.surface_extension, &opts.edge_extensions[..]);
        let taken = (&each[..], &reaches[..], &cut_bands[..]);
        // on what the steps before left of the grant: what they noted, and what only their reports state
        let mut left = crate::straight_on::left(since, cx);
        left.charge(work)?;
        let before = left.used();
        match run_into::into_walls(
            body,
            &columns,
            taken,
            asked,
            stood.is_empty(),
            (&mut left, &mut *cx),
        )? {
            run_into::Into::Untold => return Ok(None),
            run_into::Into::Runs(at, left_out) => {
                into_work = left.used() - before;
                runs = at;
                let kept = columns.into_iter().enumerate();
                let kept = kept.filter(|(i, _)| !left_out.contains(i));
                columns = kept.map(|(_, c)| c).collect();
            }
        }
    }
    let into_at: BTreeMap<EdgeId, &run_into::Past> = runs.iter().map(|r| (r.foot, r)).collect();
    let runs_into = |c: &WallColumn| c.feet.iter().find_map(|g| into_at.get(g).copied());
    // a cone planned for a blend that runs on into it, where none does
    if carry == Cones::AtEnds {
        columns.retain(|c| c.carried.is_none() || runs_into(c).is_some());
        if columns.is_empty() {
            return Ok(None);
        }
    }
    let into: BTreeSet<VertexId> = runs.iter().map(|r| r.vertex).collect();
    let mut mids = Vec::with_capacity(picked.len());
    for &e in &picked {
        let Some(m) = edge_middle_along(body, e) else {
            return Ok(None);
        };
        mids.push(m);
    }
    // each pick's own columns: those on a face of its edge whose feet its band meets, its
    // contact line on that face running into the wall standing there (t2's 1218zzDN: the
    // pick, the foot and the wall, never any box that meets a wall's or a foot's)
    let mut foot_hulls = Vec::with_capacity(columns.len());
    for column in &columns {
        let mut feet = Vec::with_capacity(column.feet.len());
        for &g in &column.feet {
            let Some(h) = foot_hull(body, g) else {
                return Ok(None);
            };
            feet.push(h);
        }
        foot_hulls.push(feet);
    }
    let stops_on: Vec<Vec<usize>> = each
        .iter()
        .zip(&bands)
        .map(|(p, band)| {
            let faces = faces_of(body, p.edge);
            let hull = Hull::from(band);
            columns
                .iter()
                .zip(&foot_hulls)
                .enumerate()
                .filter(|(_, (c, feet))| {
                    faces.contains(&c.face) && feet.iter().any(|f| hull.meets(f, tolerance))
                })
                .map(|(i, _)| i)
                .collect()
        })
        .collect();
    // the part without the walls' solids: each column's box below the face cut away; and
    // what the part has within each box below and each column above the face, given back
    let mut without = start.clone();
    let mut back = Vec::with_capacity(2 * columns.len());
    // the standing picks' faces: on the part without the walls, and on each piece given back
    let mut out_faces = stood_faces.clone();
    let mut aboves = Vec::with_capacity(columns.len());
    for ((ci, column), column_feet) in columns.iter().enumerate().zip(&foot_hulls) {
        // columns carrying on this one's wall (a pocket's floor under each side's rim, a cone
        // split into a face under each pick): a pick stopped on one is stopped on this wall
        let one: Vec<bool> = columns.iter().map(|b| one_wall(body, b, column)).collect();
        // the picks this column's wall protects, stopped on it or on a column carrying on the
        // same wall, and the others (t2's 1218zzCP, 1218zzDN): another pick's cut in the box
        // below would be given back uncut, so that is refused; in the column above, and in a
        // wall carried on as its own solid, it is carried through, the return cut by the
        // other band, unless a protected band shares that part of it
        let holds: Vec<bool> = stops_on
            .iter()
            .map(|on| on.iter().any(|&j| j == ci || one.get(j) == Some(&true)))
            .collect();
        let pick = |want: bool| -> Vec<Cut> {
            cut_bands
                .iter()
                .zip(&holds)
                .filter(|&(_, &h)| h == want)
                .map(|(b, _)| b.clone())
                .collect()
        };
        let (protected, others) = (pick(true), pick(false));
        // a wall carried on as its own solid: the band's box in it cut away, and what the
        // part has there given back after the blend (only the part's own material: the
        // wall's, and the face's under it). A column that holds nothing of the wall, or
        // does not hold the wall's material each protected band reaches, is no
        // construction for the contact (t2's 1218zzCP): the route is not taken
        let run = runs_into(column);
        if let (Some(c), None) = (column.carried, run) {
            // each cut whose band holds the column's foot, on a straight edge, read against
            // the column; a cut on any other edge is held by the band box alone
            let at_foot: Vec<bool> = bands
                .iter()
                .map(|b| {
                    let hull = Hull::from(b);
                    column_feet.iter().any(|f| hull.meets(f, tolerance))
                })
                .collect();
            if sections.iter().zip(&at_foot).any(|(sec, h)| {
                *h && sec
                    .as_ref()
                    .is_some_and(|sec| reaches_past(column, &c, sec))
            }) {
                return Ok(None);
            }
            let Some(solid) = carried_solid(column, &c, cx)? else {
                return Ok(None);
            };
            let Gave::Kept(solid) = solid else {
                return Ok(None);
            };
            let Some(at) =
                Boxed::of_outline(&column.frame, &column.outer, [-column.above, column.below])
            else {
                return Ok(None);
            };
            let Some(solid) = less_others(solid, &at, &others, &protected, tolerance, cx)? else {
                return Ok(None);
            };
            if solid.faces().len() == 0 {
                return Ok(None);
            }
            match given_back(start, &solid, &stood_faces, cx)? {
                (Gave::Kept(under), on) => back.push((under, on)),
                (Gave::Empty, _) => {}
                (Gave::Refused, _) => return Ok(None),
            }
            let Some(cut) = op(&without, &solid, BooleanOp::Subtract, cx)? else {
                return Ok(None);
            };
            out_faces = followed(&out_faces, &cut.changes, &cut.body);
            cuts = Some(then(cuts, cut.changes, &cut.body));
            without = cut.body;
            continue;
        }
        let Some(boxed) = prism(
            &column.frame,
            column.below_outline.clone(),
            Vec::new(),
            [0.0, column.below],
            cx,
        )?
        else {
            return Ok(None);
        };
        let Some(under) =
            Boxed::of_outline(&column.frame, &column.below_outline, [0.0, column.below])
        else {
            return Ok(None);
        };
        let under = Hull::from(&under);
        // the box stands on the face's outer side, where a blend of the face's own edge takes
        // nothing: every pick is convex, so its cut keeps to the face's inner side, though its
        // band, grown all round, does not. Only a pick on another face can cut in the box
        let cuts_in = |((q, &held), &e): ((&Cut, &bool), &EdgeId)| {
            !held && !faces_of(body, e).contains(&column.face) && q.meets(&under, -tolerance)
        };
        if cut_bands.iter().zip(&holds).zip(&picked).any(cuts_in) {
            return Ok(None);
        }
        let given = back.len();
        // what the part has in the box below, given back after the blend: a refused
        // intersection is the route not taken, never a part without it (t2's 1218zzAE)
        match given_back(start, &boxed, &stood_faces, cx)? {
            (Gave::Kept(under), on) => back.push((under, on)),
            (Gave::Empty, _) => {}
            (Gave::Refused, _) => return Ok(None),
        }
        let Some(cut) = op(&without, &boxed, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        out_faces = followed(&out_faces, &cut.changes, &cut.body);
        cuts = Some(then(cuts, cut.changes, &cut.body));
        without = cut.body;
        let above = match run.and_then(|r| r.above.clone()) {
            Some(above) => Some(above),
            None => column_above(column, cx)?,
        };
        let Some(above) = above else {
            return Ok(None);
        };
        // what a round wall holds past a pick's end (row PF12540): taken away too, for it is given
        // back with the rest of the column, and the blend ends on the edge's own end face
        if opts.wall_foot == WallFoot::Stop {
            for past in walls_past_ends(body, column, &picked, tolerance, cx)? {
                let Some(solid) = leaning_solid(column, &column.outer, &past, cx)? else {
                    return Ok(None);
                };
                let Some(held) = op(&above, &solid, BooleanOp::Intersect, cx)? else {
                    return Ok(None);
                };
                work += held.report.work;
                if held.body.faces().len() == 0 {
                    continue;
                }
                let Some(cut) = op(&without, &held.body, BooleanOp::Subtract, cx)? else {
                    return Ok(None);
                };
                work += cut.report.work;
                out_faces = followed(&out_faces, &cut.changes, &cut.body);
                cuts = Some(then(cuts, cut.changes, &cut.body));
                without = cut.body;
            }
        }
        // under [`WallFoot::CutUnder`] the part's material within the column below the face
        // is not given back: the blend cuts under the wall's foot, the wall standing whole
        // over it (row PF5612, Brett D69; PF5590's prototype), but that of a wall that ends a
        // picked edge ([`EndWall`]), given back in either setting. Each with its region and the
        // one pick it is for, where that is not every pick the column protects
        let mut returns: Vec<(Vec<Segment>, Brep, Option<EdgeId>)> = Vec::new();
        let alone = column.feet.len() == 1;
        if opts.wall_foot == WallFoot::Stop {
            let ahead = column.ends.iter().filter_map(|end| end.front);
            let ahead: Vec<fronts::Front> =
                ahead.filter(|f| f.stands != fronts::Ahead::Kept).collect();
            if ahead.is_empty() {
                returns.push((column.outer.clone(), above.clone(), None));
            } else {
                // (a column of leaning walls is no region of the face)
                if column.leaning.is_some() {
                    return Ok(None);
                }
                let mine = picked.iter().zip(&holds).filter(|&(_, &h)| h);
                let mine: Vec<EdgeId> = mine.map(|(&e, _)| e).collect();
                let Some(regions) = fronts::held(column, &ahead, &mine, cx)? else {
                    return Ok(None);
                };
                for (region, own) in regions {
                    let Some((outline, made)) = region_above(column, &region, cx)? else {
                        return Ok(None);
                    };
                    returns.push((outline, made, own));
                }
            }
        }
        for end in &column.ends {
            // the blend runs on there, into the wall itself (row PF13029)
            if end_vertex(body, end).is_some_and(|v| into.contains(&v)) {
                continue;
            }
            // a run of one foot gives its whole region back above, which may end short of the
            // part: a wall across the part has its far side's foot on another face
            let runs_past = !alone || end.past.is_some();
            let under = opts.wall_foot == WallFoot::CutUnder;
            if end.plane.is_none() && column.leaning.is_none() {
                let Some(regions) = end.regions(column, [under, runs_past], cx)? else {
                    return Ok(None);
                };
                for (region, own) in regions {
                    let Some((outline, made)) = region_above(column, &region, cx)? else {
                        return Ok(None);
                    };
                    returns.push((outline, made, own));
                }
                continue;
            }
            if under {
                let Some(wall) = end.solid(column, false, cx)? else {
                    return Ok(None);
                };
                let within = if alone {
                    wall
                } else {
                    match op(&wall, &above, BooleanOp::Intersect, cx)? {
                        Some(done) => done.body,
                        None => return Ok(None),
                    }
                };
                returns.push((end.outline.clone(), within, None));
            }
            if runs_past {
                let Some(past) = end.solid(column, true, cx)? else {
                    return Ok(None);
                };
                returns.push((end.past_outline().to_vec(), past, Some(end.pick)));
            }
        }
        // one flat wall on one straight foot holds all behind its plane for each of the picks it ends: what
        // is given back behind it past the end of one of them is no other's to take (row PF13424). Past any
        // other wall, and from any other pick, each band is cut out; a blend that runs on into the wall
        // itself is not held by it
        let held_all = column.leaning.as_ref().is_some_and(|l| l.holds_all);
        let held_too: BTreeSet<EdgeId> = column
            .ends
            .iter()
            .filter(|w| held_all && !end_vertex(body, w).is_some_and(|v| into.contains(&v)))
            .map(|w| w.pick)
            .collect();
        for (outline, solid, own) in returns {
            if solid.faces().len() == 0 {
                continue;
            }
            let Some(at) = Boxed::of_outline(&column.frame, &outline, [-column.above, 0.0]) else {
                return Ok(None);
            };
            let split = own.map(|own| {
                let of = |want: bool| -> Vec<Cut> {
                    let mine = cut_bands.iter().zip(&picked);
                    mine.filter(|&(_, &e)| (e == own) == want && (want || !held_too.contains(&e)))
                        .map(|(b, _)| b.clone())
                        .collect()
                };
                (of(true), of(false))
            });
            let (protected, others) = split
                .as_ref()
                .map_or((&protected, &others), |(p, o)| (p, o));
            let Some(returned) = less_others(solid, &at, others, protected, tolerance, cx)? else {
                return Ok(None);
            };
            // the other bands may take the whole column: nothing of it is given back
            let gave = if returned.faces().len() == 0 {
                (Gave::Empty, Vec::new())
            } else {
                given_back(start, &returned, &stood_faces, cx)?
            };
            match gave {
                (Gave::Kept(over), on) => back.push((over, on)),
                (Gave::Empty, _) => {}
                (Gave::Refused, _) => return Ok(None),
            }
        }
        // beside a wall read to cover the edge from its end ([`crate::side_trim`]) the wall and its
        // material carried on through the face are given back as one: they share the face's plane,
        // and the wall alone would meet a round as high as its foot ends along no more than the
        // edge of a gap narrower than the zone (row PF8927)
        // perf: PF8927: the same number of Booleans, one of them here on smaller bodies
        let covers = |r: &Reached| {
            let ends_it =
                |w: &EndWall| w.pick == r.pick && (w.plane.is_some() || !w.rounds.is_empty());
            r.side == column.face
                && column.feet.contains(&r.foot)
                && column.ends.iter().any(ends_it)
        };
        if stood_faces.is_empty() && judged.iter().any(covers) {
            let mut one: Option<Brep> = None;
            for (piece, _) in back.drain(given..) {
                one = Some(match one {
                    None => piece,
                    Some(so_far) => {
                        let Some(joined) = op(&so_far, &piece, BooleanOp::Union, cx)? else {
                            return Ok(None);
                        };
                        work += joined.report.work;
                        joined.body
                    }
                });
            }
            back.extend(one.map(|one| (one, Vec::new())));
        }
        aboves.push(above);
    }
    let mut left = crate::straight_on::left(since, cx);
    if !runs.is_empty() {
        left.charge(work)?;
    }
    let before = left.used();
    for run in &runs {
        let paid = (&mut left, &mut *cx);
        let got = run_into::op(start, &run.front, BooleanOp::Intersect, paid)?;
        let on = got
            .as_ref()
            .map_or_else(Vec::new, |d| followed(&stood_faces, &d.changes, &d.body));
        match given(got) {
            Gave::Kept(front) => back.push((front, on)),
            Gave::Empty => continue,
            Gave::Refused => return Ok(None),
        }
        let paid = (&mut left, &mut *cx);
        let Some(cut) = run_into::op(&without, &run.front, BooleanOp::Subtract, paid)? else {
            return Ok(None);
        };
        out_faces = followed(&out_faces, &cut.changes, &cut.body);
        cuts = Some(then(cuts, cut.changes, &cut.body));
        without = cut.body;
    }
    into_work += left.used() - before;
    // keeping the edges, a column the contact line on its face runs through past the part's
    // own material (the floor under a wedge rounded deeper than the floor is thick, row
    // PF5459): the column filled, so the face is carried on through it and the round keeps
    // its own section there, not the edge where the part's face ends (an edge of the part
    // without the walls only, beneath the feature: the answer would follow the floor's
    // thickness); the fill cut away again before the part's material is given back
    // perf: PF5459, PF6593: keeping the edges, on a straight picked edge between planes, the
    // stations of [`crate::past_part`]: at each a point classification, and where the contact is
    // past the part three picks of the part and of each column, and a classification for each
    // stretch up to the exit; where one runs past the part, a Boolean before the blend and one
    // after (rolling past leaves the face at that edge along its own circle, the same round, so
    // it is not read)
    // of a request of several picks, only where a round comes past an outer far edge of the part without
    // the walls (row PF7336): any other rolls as before, and a reading left undecided would cost it this
    // route
    let mut filled = Vec::new();
    // the rounds that come past a wall's foot, which the part without the walls may show as an outer edge;
    // read, looked up and carried over on one budget
    let mut feet = cx.budget();
    let on_feet = match opts.edge_overflow {
        EdgeOverflow::KeepEdges | EdgeOverflow::RollPast | EdgeOverflow::NoFarEdge => {
            BTreeSet::new()
        }
        EdgeOverflow::KeepGrooveRim | EdgeOverflow::FeetDecided => {
            noted(&mut feet, cx, |b, cx| {
                crate::kept_first::past_feet(body, asks, b, cx.stop)
            })?
        }
    };
    let reads = match opts.edge_overflow {
        EdgeOverflow::KeepEdges => true,
        EdgeOverflow::RollPast | EdgeOverflow::NoFarEdge => false,
        EdgeOverflow::KeepGrooveRim | EdgeOverflow::FeetDecided => {
            let picks = each.iter().filter_map(|p| Some((asks.get(p.ask)?, p.edge)));
            noted(&mut feet, cx, |b, cx| {
                crate::kept_first::any_past_outer(&without, picks, &on_feet, b, cx.stop)
            })?
        }
    };
    if reads {
        // every column read on the part before any is filled: a filled column stands past an end
        // of the edge, and the next read on it would answer by the columns' order (row PF6593)
        // a side whose readings leave a fill undecided is the route not taken, never an unfilled one
        let parts = (start, &without);
        let Some(past) = crate::past_part::runs_past_part(parts, &aboves, &each, asks, cx)? else {
            return Ok(None);
        };
        for (above, _) in aboves.iter().zip(past).filter(|&(_, past)| past) {
            let Some(fill) = op(&without, above, BooleanOp::Union, cx)? else {
                return Ok(None);
            };
            out_faces = followed(&out_faces, &fill.changes, &fill.body);
            cuts = Some(then(cuts, fill.changes, &fill.body));
            without = fill.body;
            filled.push(above);
        }
    }
    // a side of a box may have cut a pick in pieces (issue 4101): one edge again where they join, and
    // every piece blended where they do not
    let (without, before, mut out_faces) = reading(since, cx, |b, cx| {
        let now = (without, cuts.unwrap_or_default(), out_faces);
        crate::pick_pieces::one_again(body, now, &picked, b, cx)
    })?;
    // the picked edges again, through their middles
    let mut found: Vec<Vec<EdgeId>> = Vec::with_capacity(mids.len());
    let beside = edges_beside(&without, cx)?;
    for &mid in &mids {
        let Some(through) = edges_through(&without, &beside, mid, tolerance, None, cx)? else {
            return Ok(None);
        };
        if through.is_empty() {
            return Ok(None);
        }
        found.push(through);
    }
    let all = reading(since, cx, |b, cx| {
        crate::pick_pieces::all_pieces(body, &without, &before, &picked, &mut found, b, cx)
    })?;
    if !all {
        return Ok(None);
    }
    // each pick's own ask carried on (t2's 1218zz91: never the first ask's section and size
    // for every edge)
    let on = reading(since, cx, |b, cx| {
        carried_by(
            (body, &without, &before),
            (asks, opts),
            (&each, &found),
            tolerance,
            |n| crate::opposite::pay(b, cx.stop, n),
        )
    })?;
    let Some((moved, mut moved_opts)) = on else {
        return Ok(None);
    };
    if over {
        let read = |b: &mut Budget, cx: &mut Cx<'_>| {
            other_ends::styles_there(
                body,
                &without,
                opts,
                (&each, &found),
                tolerance,
                (b, cx.stop),
            )
        };
        let Some(styles) = reading(since, cx, read)? else {
            return Ok(None);
        };
        moved_opts.end_at = styles;
    }
    // an end on a wall that stands there keeps it, whatever is asked of a face that stops (row PF12843)
    let mut budget = cx.budget();
    let on_walls = standing::ends_on_walls(
        (body, &without),
        &columns,
        (&each, &found, &reaches),
        (&moved_opts, &into),
        tolerance,
        (&mut budget, cx),
    );
    cx.scratch.note_charged(budget.uncounted());
    match on_walls? {
        standing::Ends::AsAsked => {}
        standing::Ends::These(ends) => moved_opts.edge_extensions = ends,
        standing::Ends::Untold => return Ok(None),
    }
    // the rounds of several picks that keep an outer far edge once the walls are gone (row PF7336)
    let now = (picked.iter().zip(&found)).map(|(&e, now)| (e, now.as_slice()));
    let on_feet = noted(&mut feet, cx, |b, cx| {
        crate::kept_first::feet_now(now, &on_feet, b, cx.stop)
    })?;
    let blended =
        match crate::kept_first::without_walls(&without, &moved, &on_feet, &moved_opts, cx) {
            // the walls run on to are gone: what is left is the other ends' own blend
            Ok(None) if over => {
                let rest =
                    |cx: &mut Cx<'_>| crate::insert::blend_given(&without, &moved, &moved_opts, cx);
                crate::straight_on::noted(since, cx, rest, |m| m.done.report.work)
            }
            Ok(None) => crate::insert::blend_seams(
                &without,
                &moved,
                &moved_opts,
                crate::plan::Earlier::default(),
                cx,
            ),
            Ok(Some(done)) => Ok(done),
            Err(e) => Err(e),
        };
    #[cfg(test)]
    let blended = tests::injected(blended, cx.stop);
    let blended = match blended {
        Ok(done) => done,
        Err(e) => {
            // on the part without the walls: named by the first pick, its cause that part's
            let named = |e| match picked.first() {
                Some(&edge) => InsertError::RunOutDefect {
                    edge,
                    cause: Box::new(RunOutWhy::Blend(Box::new(e))),
                },
                None => e,
            };
            return gave_nothing(e, named, cx).map(|()| None);
        }
    };
    let Blended { done, made, .. } = blended;
    // what the other ends' own blend says of them
    let ran_there = if over {
        let picks = (&picked[..], &found[..]);
        let said = &done.report.warnings;
        reading(since, cx, |b, cx| {
            let paid = (b, cx.stop);
            other_ends::ran_on_there(body, &without, picks, said, tolerance, paid)
        })?
    } else {
        Vec::new()
    };
    out_faces = followed(&out_faces, &done.changes, &done.body);
    let mut changes = before.clone().then(done.changes, &done.body, |o| o);
    work += done.report.work;
    // the part's material within each column given back, each fill cut away first
    let mut out = done.body;
    let mut joins: Option<Changes> = None;
    for fill in filled {
        // under [`WallFoot::CutUnder`] only what the fill added past the part is cut away
        // again: within the part, the blend's cut stands (row PF5612)
        let gap;
        let fill = match opts.wall_foot {
            WallFoot::Stop => fill,
            WallFoot::CutUnder => {
                let Some(g) = op(fill, start, BooleanOp::Subtract, cx)? else {
                    return Ok(None);
                };
                gap = g.body;
                &gap
            }
        };
        let Some(cut) = op(&out, fill, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        out_faces = followed(&out_faces, &cut.changes, &cut.body);
        joins = Some(then(joins, cut.changes, &cut.body));
        work += cut.report.work;
        out = cut.body;
    }
    for (kept, on) in &back {
        let Some(joined) = op(&out, kept, BooleanOp::Union, cx)? else {
            return Ok(None);
        };
        out_faces = followed(&out_faces, &joined.changes, &joined.body);
        for m in joined_on(on, &joined.changes, &joined.body) {
            if !out_faces.iter().any(|o| o.face == m.face) {
                out_faces.push(m);
            }
        }
        joins = Some(then(joins, joined.changes, &joined.body));
        work += joined.report.work;
        out = joined.body;
    }
    let joins = joins.unwrap_or_default();
    // the made faces as they are after the joins, each named by the asked edge it runs on
    let ask_of = |e: EdgeId| asked.iter().position(|a| a.edges.contains(&e)).unwrap_or(0);
    let mut faces = Vec::new();
    for m in made {
        // the pick whose middle found the made face's edge again, else the one the edit kept
        let original = each
            .iter()
            .zip(&found)
            .find(|(_, f)| f.contains(&m.edge))
            .map(|(p, _)| p.edge)
            .or_else(|| {
                picked
                    .iter()
                    .copied()
                    .find(|&p| before.edges.kept(p).contains(&m.edge))
            })
            .or_else(|| picked.first().copied());
        let Some(original) = original else {
            continue;
        };
        for f in joins.faces.kept(m.face) {
            if out.face(f).is_some() {
                faces.push(MadeFace {
                    wedge: None,
                    face: f,
                    edge: original,
                    chain: m.chain,
                    ask: ask_of(original),
                    blend: m.blend.clone(),
                });
            }
        }
    }
    if faces.is_empty() {
        return Ok(None);
    }
    // the standing picks' own. Where the two cuts lie in one plane (two equal chamfers on a riser
    // as high as it stands back) a join can make one face of them and a later one part it again,
    // each piece then followed from both: one that lies on a standing pick's face as it was made
    // is that pick's
    // perf: PF6819: only a face followed from both: a read of the made face at each of its edges
    let mut own_faces = Vec::with_capacity(faces.len());
    for f in faces {
        let mut stands = false;
        for m in out_faces.iter().filter(|m| m.face == f.face) {
            for s in stood_faces.iter().filter(|s| s.edge == m.edge) {
                stands = stands || lies_on(&out, f.face, start, s.face, cx)?;
            }
        }
        if !stands {
            own_faces.push(f);
        }
    }
    let mut faces: Vec<MadeFace> = own_faces;
    // their chains numbered after the others'
    let chains = faces.iter().map(|m| m.chain + 1).max();
    for m in out_faces {
        if !faces.iter().any(|f| f.face == m.face) {
            faces.push(MadeFace {
                chain: m.chain + chains.unwrap_or(0),
                ask: ask_of(m.edge),
                ..m
            });
        }
    }
    changes = changes.then(joins, &out, |o| o);
    let changes = own(changes, &faces);
    // the pin's round into a wall, tried after the blend's refusal (PF5313); a chamfer
    // judged into the wall under [`WallFoot::Stop`] takes it as its route, owing nothing
    if route == Route::PinRetry {
        for m in &faces {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(m.face)));
        }
    }
    // columns that competed were ordered by distances known to [`NEAR_FINE`] of a size: two that
    // differ by less are not told apart
    if competed {
        for m in &faces {
            let at = Some(Entity::Face(m.face));
            cx.scratch.owe(Owed::WallColumnOrder, at);
        }
    }
    let mut warnings = settle(&mut out, cx.scratch, mark);
    warnings.extend(ran_past(body, &columns, cx.doc.resolution().approx().mm()));
    warnings.extend(ran_there);
    // (the steps of PF13029 are noted, and stated beside the others')
    let report = Report::new(warnings, Vec::new(), Vec::new(), work + into_work);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        faces,
        Vec::new(),
    )))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
pub(crate) mod tests {
    use super::{
        BodyqError, Boxed, Carried, Covered, Cut, Foot, Gave, Hull, InsertError, Near, Over,
        PicksOn, Reached, Rim, Rounded, Segment, beyond_open_run, carried_run, closes_to_point,
        corner_beyond, covered_until, edge_point, faces_of, far_run, farthest, feet_of_run, given,
        goes_round, largest, leaning_walls, less_others, lowest_over, lowest_pick, near_run,
        nearest_by, outline_rounds, past_ends_read, picks_beside, proved_far, rounded_runs, runs,
        short_of_station, straightened, within,
    };
    use crate::flat::Halt;
    use crate::past_opening::prism;
    use std::sync::Arc;

    use scx_bodyq::{BodyqDefect, BodyqUnsupported};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document, Edge, EdgeId, Entity, FaceId};
    use scx_curve::{Circle, Curve, CurveError, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made;

    /// The failures put in the route's own blends: the call's stop (by address, so the tests
    /// beside it run as they are), the blends to let through first, and the failure.
    static INJECT: std::sync::Mutex<Vec<(usize, usize, InsertError)>> =
        std::sync::Mutex::new(Vec::new());

    /// `made`, or the failure asked for this blend of the call `stop` is of ([`INJECT`]).
    pub(super) fn injected<T>(made: Result<T, InsertError>, stop: &Stop) -> Result<T, InsertError> {
        let mut asked = INJECT.lock().unwrap();
        let key = std::ptr::from_ref(stop) as usize;
        let Some(i) = asked.iter().position(|(k, _, _)| *k == key) else {
            return made;
        };
        if asked[i].1 == 0 {
            return Err(asked.remove(i).2);
        }
        asked[i].1 -= 1;
        made
    }

    /// A plate whose outline has a dent of three sides in each of `n` lengths of its front, its top face, and that
    /// face's edges in the outline's order.
    pub(crate) fn dented(n: usize) -> (Brep, FaceId, Vec<EdgeId>) {
        let ten = |k: usize| 10.0 * f64::from(u32::try_from(k).unwrap());
        let long = ten(n);
        let mut ring = Vec::new();
        for k in 0..n {
            let x = ten(k);
            ring.extend([[x, 0.0], [x + 6.0, 0.0], [x + 6.0, 2.0], [x + 10.0, 2.0]]);
        }
        ring.extend([[long, 20.0], [0.0, 20.0]]);
        let at = |i: usize| Point2::new(ring[i % ring.len()][0], ring[i % ring.len()][1]);
        let sides = (0..ring.len()).map(|i| Segment::line(at(i), at(i + 1)));
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let made = prism(
            &Frame::WORLD,
            sides.collect(),
            Vec::new(),
            [0.0, 5.0],
            &mut plain.cx(&doc),
        );
        let body = made.unwrap().unwrap();
        let top = body
            .faces()
            .map(scx_brep::Face::id)
            .find(|&f| scx_bodyq::outward_plane(&body, f).is_ok_and(|p| p.outward.z > 0.5));
        let top = top.unwrap();
        let side = |i: usize| {
            let mid = at(i) + (at(i + 1) - at(i)) * 0.5;
            let on = |e: &Edge<'_>| {
                let m = e.start().point() + (e.end().point() - e.start().point()) * 0.5;
                (m - Point3::new(mid.x, mid.y, 5.0)).length() < 1e-9
            };
            body.edges().find(on).unwrap().id()
        };
        let edges = (0..ring.len()).map(side).collect();
        (body, top, edges)
    }

    /// The feet of a run that end a pick are found from the picks' own two neighbours, each paid for: in step with
    /// the feet and the picks, not their product, with the one pick that is met the last of all, or none. The order is
    /// the run's, and at one foot the picks'. On any less than it needs it runs out, and a stop is answered first.
    // (review 1383P)
    #[test]
    fn the_picks_a_run_ends_are_found_from_the_picks_neighbours() {
        let work = [8, 16, 32].map(|n| {
            let (body, top, edges) = dented(n);
            let last = edges.len() - 1;
            // each length's first side picked, and the far side the last of all
            let mut picks: Vec<EdgeId> = (0..n).map(|k| edges[4 * k]).collect();
            picks.push(edges[last - 1]);
            // sides next to no pick but, the last foot, the far one's neighbour
            let mut feet: Vec<EdgeId> = (0..n - 1).map(|k| edges[4 * k + 2]).collect();
            feet.push(edges[last - 2]);
            let read = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let mut loops = crate::opening::Loops::default();
                let made = picks_beside(
                    &body,
                    top,
                    picks.iter().copied(),
                    &mut loops,
                    &mut budget,
                    stop,
                )
                .and_then(|on| feet_of_run(&feet, &on, &mut budget, stop));
                (made, budget.used())
            };
            let go = Stop::new();
            let (made, used) = read(u64::MAX, &go);
            let (all, ends) = made.unwrap();
            assert_eq!(all.len(), feet.len());
            assert_eq!(ends, [(n - 1, [edges[last - 2], edges[last - 1]])]);
            // the loop's uses, a unit a pick, one a foot and one a pick met
            assert_eq!(used, (edges.len() + picks.len() + feet.len() + 1) as u64);
            for limit in [0, 1, used / 2, used - 1] {
                let (made, spent) = read(limit, &go);
                assert!(matches!(made, Err(Halt::Exhausted(_))), "{limit} of {used}");
                assert_eq!(spent, limit + 1);
            }
            go.set();
            let (made, spent) = read(u64::MAX, &go);
            assert!(matches!(made, Err(Halt::Stopped)));
            assert_eq!(spent, 0);
            used
        });
        assert!(work[2] <= 2 * work[1] && work[1] <= 2 * work[0], "{work:?}");
        // both ends of one foot on picks, given last first
        let (body, top, edges) = dented(2);
        let picks = [edges[3], edges[1], edges[8]];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut loops = crate::opening::Loops::default();
        let on = picks_beside(
            &body,
            top,
            picks.iter().copied(),
            &mut loops,
            &mut budget,
            &stop,
        )
        .unwrap();
        let (_, ends) = feet_of_run(&[edges[0], edges[2]], &on, &mut budget, &stop).unwrap();
        let want = [
            (0, [edges[0], edges[1]]),
            (1, [edges[2], edges[3]]),
            (1, [edges[2], edges[1]]),
        ];
        assert_eq!(ends, want);
    }

    /// Whether a pick's blend goes on round its far end is read off the picks' own neighbours, listed once for a
    /// face: with every other pick elsewhere it does not, with the one beside it given the last of all it does, and
    /// the list costs a unit a use and a pick. On one unit less it runs out, and a stop in the middle of the list
    /// is answered at the next pick. (row PF13424, review 1435D)
    #[test]
    fn a_blend_goes_round_onto_the_pick_beside_it_alone() {
        let work = [8, 32].map(|n| {
            let (body, top, edges) = dented(n);
            let last = edges.len() - 1;
            let apart: Vec<EdgeId> = (0..n).map(|k| edges[4 * k]).collect();
            let mut met = apart.clone();
            met.push(edges[last]);
            let read = |picks: &[EdgeId], limit: u64, halt: Option<usize>| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let mut loops = crate::opening::Loops::default();
                let given = picks.iter().enumerate().map(|(i, &q)| {
                    if halt == Some(i) {
                        stop.set();
                    }
                    q
                });
                let made = picks_beside(&body, top, given, &mut loops, &mut budget, &stop);
                (made, budget.used())
            };
            let (missed, used) = read(&apart, u64::MAX, None);
            let missed = missed.unwrap();
            assert!(apart.iter().all(|&q| !goes_round(&missed, q)));
            assert_eq!(used, (edges.len() + apart.len()) as u64);
            // the first edge and the last are neighbours
            let (on, all) = read(&met, u64::MAX, None);
            let on = on.unwrap();
            assert!(goes_round(&on, edges[0]) && goes_round(&on, edges[last]));
            assert!(!goes_round(&on, edges[4]));
            assert_eq!(all, used + 1);
            assert!(read(&met, all, None).0.is_ok());
            let (short, _) = read(&met, all - 1, None);
            assert!(matches!(short, Err(Halt::Exhausted(_))));
            for at in [0, n / 2, n] {
                let (stopped, spent) = read(&met, u64::MAX, Some(at));
                assert!(matches!(stopped, Err(Halt::Stopped)));
                // (the face's loops are walked at the first pick)
                let walked = if at == 0 { 0 } else { edges.len() + at };
                assert_eq!(spent, walked as u64);
            }
            used
        });
        assert!(work[1] <= 4 * work[0], "{work:?}");
    }

    /// t2's 1291F: a cut 1000 along an oblique way falls where it does with the frame 2^30 out. Made
    /// of a point out there the way lost its last bits, and the cut fell nine zones late.
    #[test]
    fn a_station_far_from_the_origin_is_the_same_station() {
        let at = |x: f64, y: f64| Point2::new(0.6 * x - 0.8 * y, 0.8 * x + 0.6 * y);
        let corners = [
            at(0.0, -5.0),
            at(2000.0, -5.0),
            at(2000.0, 5.0),
            at(0.0, 5.0),
        ];
        let outline: Vec<Segment> = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let far = f64::from(1_u32 << 30);
        for origin in [Point3::ORIGIN, Point3::new(far, far, 0.0)] {
            let frame =
                Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let until = (origin, Vec3::new(0.6, 0.8, 0.0), 1000.0);
            let kept = short_of_station(&outline, &frame, until, 5e-6).unwrap();
            assert_eq!(kept.len(), 4);
            let last = kept
                .iter()
                .map(|s| 0.6 * s.start().x + 0.8 * s.start().y)
                .fold(f64::MIN, f64::max);
            assert!((last - 1000.0).abs() < 1e-9, "{origin:?}: {last}");
        }
    }

    /// t2's review 1222zB: a step 2 high standing 0.5 back, its top edge and the slab's before it
    /// chamfered 1. A defect, a spent budget or a stop, however deep, in the standing pick's own
    /// blend or in the one on the part without the wall is the call's answer by its kind; a
    /// refusal there is no plan, and the wall's own refusal stands.
    #[test]
    fn a_fault_in_a_blend_of_the_route_is_the_call_s_answer() {
        use scx_num::error::ErrorKind;
        let doc = Document::default();
        let block = |at: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            made::block(&at, size.map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        let (slab, step) = (
            block([0.0, 0.0, -10.0], [60.0, 30.0, 10.0]),
            block([0.0, 0.5, 0.0], [60.0, 29.5, 2.0]),
        );
        let how = scx_boolean::BooleanOp::Union;
        let body = scx_boolean::boolean(&slab, &step, how, &mut PlainCx::new().cx(&doc));
        let body = body.unwrap().body;
        let edges = [[30.0, 0.0, 0.0], [30.0, 0.5, 2.0]].map(|[x, y, z]| {
            let found = body.edges().find(|e| {
                super::edge_middle(&body, e.id())
                    .is_some_and(|m| (m - Point3::new(x, y, z)).length() < 1e-9)
            });
            found.unwrap().id()
        });
        let ask = crate::BlendAsk {
            edges: edges.to_vec(),
            size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0))),
            section: scx_surface::blend::Section::Chord,
        };
        let call = |fault: Option<(usize, InsertError)>| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let key = std::ptr::from_ref(&stop) as usize;
            let put = fault.is_some();
            if let Some((at, why)) = fault {
                INJECT.lock().unwrap().push((key, at, why));
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // rolled past the riser's foot, or no blend reaches the wall (row PF7858)
            let opts = crate::BlendOptions {
                edge_overflow: crate::EdgeOverflow::RollPast,
                ..crate::BlendOptions::default()
            };
            let asks = std::slice::from_ref(&ask);
            let got = crate::blend_with(&body, asks, &opts, &mut cx).map(|_| ());
            let asked = INJECT.lock().unwrap();
            assert!(!asked.iter().any(|(k, _, _)| *k == key), "not reached");
            drop(asked);
            assert!(put || got.is_ok(), "{got:?}");
            got
        };
        call(None).unwrap();
        let within = |cause: BodyqError| InsertError::RunOutDefect {
            edge: edges[0],
            cause: Box::new(super::RunOutWhy::Bodyq(cause)),
        };
        for at in [0, 1] {
            let e = call(Some((at, InsertError::Full))).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Defect, "blend {at}: {e:?}");
            let named = match &e {
                InsertError::Full => at == 0,
                InsertError::RunOutDefect { edge, cause } => {
                    at == 1
                        && *edge == edges[0]
                        && matches!(&**cause, super::RunOutWhy::Blend(c) if **c == InsertError::Full)
                }
                _ => false,
            };
            assert!(named, "blend {at}: {e:?}");

            let e = call(Some((at, within(BodyqError::Cancelled)))).unwrap_err();
            assert_eq!(e, InsertError::Stopped, "blend {at}");
            let e = call(Some((at, within(BodyqError::Exhausted { limit: 7 })))).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "blend {at}: {e:?}");

            let e = call(Some((at, InsertError::OtherDocument))).unwrap_err();
            assert!(
                matches!(e, InsertError::IntoMaterial { .. }),
                "blend {at}: {e:?}"
            );
        }
    }

    /// Picks joined end to end are one group whatever their order, and a long chain is charged
    /// by its length.
    #[test]
    fn picks_joined_end_to_end_are_one_group() {
        let (body, _) = long_edge();
        let doc = Document::default();
        let all: Vec<EdgeId> = body.edges().map(Edge::id).collect();
        // the four edges about one face, and one across that no end of them holds
        let face = body.faces().next().unwrap();
        let about: Vec<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        let on: Vec<_> = about
            .iter()
            .filter_map(|&e| super::ends(&body, e))
            .flatten()
            .collect();
        let apart = all
            .iter()
            .copied()
            .find(|&e| super::ends(&body, e).is_some_and(|vs| vs.iter().all(|v| !on.contains(v))));
        let mut picked = vec![about[0], about[2], apart.unwrap(), about[1]];
        for _ in 0..picked.len() {
            picked.rotate_left(1);
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let groups = super::Groups::of(&body, &picked, &mut cx).unwrap();
            assert_eq!(cx.scratch.charged(), 4);
            let with = groups.with([about[2]]);
            for &q in &picked {
                assert_eq!(groups.holds(&with, q), q != apart.unwrap());
            }
        }
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = super::Groups::of(&body, &picked, &mut cx);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// A block with an edge along `y = 0` from x = -170 to 150 at height 3, and that edge.
    fn long_edge() -> (Brep, EdgeId) {
        let corner = Frame::new(Point3::new(-170.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [320.0, 20.0, 3.0].map(Length::from_mm);
        let body = made::block(&corner, size, &Document::default())
            .unwrap()
            .body;
        let long = body
            .edges()
            .find(|e| {
                let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                (a.x - b.x).abs() > 300.0 && a.y.abs() < 1e-9 && a.z > 1.0
            })
            .map(Edge::id)
            .unwrap();
        (body, long)
    }

    /// t2's 1221zzZX: [`long_edge`] passes over a rectangle 10 wide between two of 17 even
    /// readings (at -10 and 10). It stands over it; not over one beside it, nor one it only
    /// touches the plane of.
    #[test]
    fn an_edge_crossing_a_narrow_box_between_readings_stands_over_it() {
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let (body, long) = long_edge();
        let over = |z: f64, lo: [f64; 2], hi: [f64; 2]| {
            let [lo, hi] = [lo, hi].map(|p| Point2::new(p[0], p[1]));
            lowest_over(
                &body,
                long,
                &at(z),
                Over::Box([lo, hi]),
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .is_some()
        };
        assert!(over(0.0, [-5.0, -5.0], [5.0, 5.0]));
        assert!(!over(0.0, [-5.0, 1.0], [5.0, 5.0]));
        assert!(!over(3.0, [-5.0, -5.0], [5.0, 5.0]));
        assert!(!over(0.0, [160.0, -5.0], [170.0, 5.0]));
    }

    /// The search of [`long_edge`] over that rectangle ends at a stop, and at a spent budget
    /// with what it read charged to the operation (t2's 1222eD).
    #[test]
    fn a_search_along_an_edge_ends_at_a_stop_and_charges_a_spent_one() {
        let (body, long) = long_edge();
        let doc = Document::default();
        let search = |cx: &mut Cx<'_>| {
            let [lo, hi] = [Point2::new(-5.0, -5.0), Point2::new(5.0, 5.0)];
            let over = Over::Box([lo, hi]);
            lowest_pick(&body, [long].iter(), &Frame::WORLD, over, 1e-5, cx)
        };
        assert!(search(&mut PlainCx::new().cx(&doc)).unwrap().is_some());
        let stop = Stop::new();
        stop.set();
        let stopped = search(&mut PlainCx::new().cx_stopping(&doc, &stop));
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
        let mut own = PlainCx::with_budget(5);
        let spent = search(&mut own.cx(&doc));
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        assert!(own.charged() >= 5, "{}", own.charged());
    }

    /// t2's 1222eD: a pick whose distance cannot be read hides no other and is itself taken as
    /// near, a defect is the search's answer, in either order of the picks.
    #[test]
    fn a_pick_that_cannot_be_read_is_near_and_hides_no_other() {
        let (body, a) = long_edge();
        let b = body.edges().map(Edge::id).find(|e| *e != a).unwrap();
        let foot = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let unread = Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Edge(a),
        }));
        for order in [[a, b], [b, a]] {
            let mut read = |of_a: Result<Option<f64>, BodyqError>, of_b: f64| {
                let near = nearest_by(
                    &order,
                    &mut cx,
                    |e, _| {
                        if e == a { of_a } else { Ok(Some(of_b)) }
                    },
                );
                let reach = within(&foot, [0.0, 1.0], 2.0, 1.0 / 16.0, |_| near.clone());
                (near, reach)
            };
            for of_a in [unread, Ok(None)] {
                for of_b in [0.5, 50.0] {
                    let (near, reach) = read(of_a, of_b);
                    let told = Near {
                        least: of_b,
                        unread: true,
                    };
                    assert_eq!(near.unwrap(), told);
                    assert!(reach.unwrap(), "{of_b}");
                }
            }
            assert!(!read(Ok(Some(40.0)), 50.0).1.unwrap());
            assert!(read(Ok(Some(40.0)), 0.5).1.unwrap());
            let (near, _) = read(Err(BodyqError::Defect(BodyqDefect::Moved)), 0.5);
            assert!(
                matches!(near, Err(InsertError::RunOutDefect { edge, .. }) if edge == a),
                "{near:?}"
            );
        }
    }

    /// t2's 1222eD: a pick `1.9999` off the foot at `x = 1/3` is within 2 of it over a span
    /// `0.04` long. No middle of the pieces down to a reach of 1/16 (the nearest at 5/16, its
    /// distance above 2) is within 2 of it, so the last piece is taken as possibly near. A pick
    /// 2.2 off is proved farther.
    #[test]
    fn a_last_piece_not_proved_farther_is_taken_as_near() {
        let foot = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let reach = |off: f64| {
            let pick = Point3::new(1.0 / 3.0, off, 0.0);
            within(&foot, [0.0, 1.0], 2.0, 1.0 / 16.0, |p| {
                Ok(Near {
                    least: p.distance(pick),
                    unread: false,
                })
            })
            .unwrap()
        };
        assert!(
            Point3::new(5.0 / 16.0, 0.0, 0.0).distance(Point3::new(1.0 / 3.0, 1.9999, 0.0)) > 2.0
        );
        assert!(reach(1.9999));
        assert!(!reach(2.2));
    }

    /// t2's 1222eD: inside a cone of radius 10 at height 0, one of its slope with its axis `off`
    /// along x and its radius `less` smaller. At 0.75 of the tolerance each, a rim of the
    /// second stands 1.5 off the first at its negative x, inside the wall's solid: a pick there
    /// may lie in it. At 0.25 each, or on the wall's own cone, it runs along the wall's side.
    #[test]
    fn a_pick_on_a_cone_shifted_and_smaller_is_read_not_taken_as_the_walls() {
        let tol = 1e-5;
        let mm = Length::from_mm;
        let slope = 0.25_f64;
        let wall = Carried {
            cone: scx_surface::Cone::new(
                Frame::WORLD,
                mm(10.0),
                scx_num::fmath::atan(slope),
                Sense::Forward,
            )
            .unwrap(),
            inside: true,
            span: [-5.0, 15.0],
        };
        let rims_held = |off: f64, less: f64| -> Vec<bool> {
            let doc = Document::default();
            let frame = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let radii = [mm(10.0 - less), mm(12.5 - less)];
            let body = made::cone(&frame, radii, mm(10.0), &doc).unwrap().body;
            let rims = body.edges().filter(|e| {
                let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                a.distance(b) < 1e-9
            });
            rims.map(|e| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                wall.may_hold(&body, e.id(), tol, &mut budget, &stop)
                    .unwrap()
            })
            .collect()
        };
        assert_eq!(rims_held(0.75 * tol, 0.75 * tol), [true, true]);
        assert_eq!(rims_held(0.25 * tol, 0.25 * tol), [false, false]);
        assert_eq!(rims_held(0.0, 0.0), [false, false]);
    }

    /// An arm 40 x 10 x 10 along `x`, `y` -5 to 5, with an upright hub of radius 12, `height` high, at
    /// each of `hubs` along it, and holes of radius 0.3 along `x` through all of it at `holes` of `z` 7.
    fn hubbed(height: f64, hubs: &[f64], holes: &[f64]) -> Brep {
        let doc = Document::default();
        let p = [[0.0, -5.0], [40.0, -5.0], [40.0, 5.0], [0.0, 5.0]];
        let p = |i: usize| Point2::new(p[i % 4][0], p[i % 4][1]);
        let outer = (0..4).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = scx_planar::Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let mut body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut with = |at: Point3, axis: Vec3, [r, h]: [f64; 2], how| {
            let x = Vec3::new(axis.y + axis.z, 0.0, axis.x);
            let at = Frame::new(at, axis, x).unwrap();
            let [r, h] = [r, h].map(Length::from_mm);
            let tool = scx_make::cylinder(&at, r, h, &mut cx).unwrap().body;
            body = scx_boolean::boolean(&body, &tool, how, &mut cx)
                .unwrap()
                .body;
        };
        for &x in hubs {
            let at = Point3::new(x, 0.0, 0.0);
            with(at, Vec3::Z, [12.0, height], scx_boolean::BooleanOp::Union);
        }
        for &y in holes {
            let at = Point3::new(-30.0, y, 7.0);
            with(at, Vec3::X, [0.3, 100.0], scx_boolean::BooleanOp::Subtract);
        }
        body
    }

    /// The edge of `body` that runs through `p`, a point of its middle to 1e-6.
    fn through(body: &Brep, p: [f64; 3]) -> EdgeId {
        let p = Point3::from_array(p);
        let mid = |e: &Edge<'_>| edge_point(body, e.id(), 0.5);
        let at = body
            .edges()
            .find(|e| mid(e).is_some_and(|q| q.distance(p) < 1e-6));
        at.unwrap().id()
    }

    /// What `read` gives with no limit, after it is held to stop with every grant short of what it
    /// spends there and once the call is stopped.
    pub(super) fn paid<T: PartialEq + core::fmt::Debug>(
        read: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>,
    ) -> (T, u64) {
        let mut whole = Budget::unlimited();
        let answer = read(&mut whole, &Stop::new()).unwrap();
        for limit in 0..whole.used() {
            let short = read(&mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(short, Err(InsertError::Exhausted(_) | InsertError::Plan(_))),
                "{limit} of {}: {short:?}",
                whole.used()
            );
        }
        let granted = read(&mut Budget::new(whole.used()), &Stop::new()).unwrap();
        assert_eq!(granted, answer);
        let stop = Stop::new();
        stop.set();
        let stopped = read(&mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
        (answer, whole.used())
    }

    /// Row PF12540: the feet of a hub at each end of an arm's side part into two runs, each of the hub's
    /// side and its top. Every foot, pair and pass is paid, so a short grant or a stop ends the read
    /// wherever it falls.
    #[test]
    fn a_parted_run_beside_two_hubs_is_paid() {
        let body = hubbed(9.14, &[0.0, 40.0], &[]);
        let reach = (144.0_f64 - 25.0).sqrt();
        let side =
            |f: &FaceId| scx_bodyq::outward_plane(&body, *f).is_ok_and(|p| p.outward.y < -0.9);
        let foot = |p: [f64; 3]| -> Foot {
            let e = through(&body, p);
            (
                e,
                faces_of(&body, e).into_iter().find(|f| !side(f)).unwrap(),
            )
        };
        let feet = [
            foot([reach, -5.0, 4.57]),
            foot([0.5 * reach, -5.0, 9.14]),
            foot([40.0 - reach, -5.0, 4.57]),
            foot([40.0 - 0.5 * reach, -5.0, 9.14]),
        ];
        let top = through(&body, [20.0, -5.0, 10.0]);
        let (doc, settings) = (Document::default(), Settings::new());
        let (count, _) = paid(|budget, stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let picks = PicksOn {
                deep: vec![(top, 1.27)],
                ends: body.edge(top).unwrap().ends().into_iter().collect(),
            };
            let mut found = Vec::new();
            for run in runs(&body, &feet, budget, stop)? {
                let on = (-Vec3::Y, &Frame::WORLD, 1.27);
                for (run, walls) in carried_run(&body, run, on, &picks, budget, &mut cx)? {
                    found.push((run.len(), walls.map(|(walls, _)| walls.round.len())));
                }
            }
            Ok(found)
        });
        assert_eq!(count, [(2, Some(1)), (2, Some(1))]);
    }

    /// A plate, 10 by 10 with its top at z = 0, and on it a pad, 8 by 6 from (1, 1), whose two corners at
    /// y = 7 are rounded by 1: the body, the plate's top edge at y = 10, and the pad's feet on the plate, those
    /// of its flat walls and those of its rounds.
    fn padded() -> (Brep, EdgeId, [Vec<Foot>; 2]) {
        let doc = Document::default();
        let c = |x: f64, y: f64| Point2::new(x, y);
        // the pad seen from the top of the plate: 8 by 6, two corners rounded by 1
        let turn = |at: Point2, a: Point2, b: Point2| Segment::arc(at, a, b, Sense::Forward);
        let outer = vec![
            Segment::line(c(1.0, 1.0), c(9.0, 1.0)),
            Segment::line(c(9.0, 1.0), c(9.0, 6.0)),
            turn(c(8.0, 6.0), c(9.0, 6.0), c(8.0, 7.0)),
            Segment::line(c(8.0, 7.0), c(2.0, 7.0)),
            turn(c(2.0, 6.0), c(2.0, 7.0), c(1.0, 6.0)),
            Segment::line(c(1.0, 6.0), c(1.0, 1.0)),
        ];
        let region = scx_planar::Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let mm = Length::from_mm;
        let span = made::Span::new(mm(-1.0), mm(5.0));
        let pad = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let corner = Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let plate = made::block(&corner, [mm(10.0); 3], &doc).unwrap().body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let how = scx_boolean::BooleanOp::Union;
        let body = scx_boolean::boolean(&plate, &pad, how, &mut cx)
            .unwrap()
            .body;
        let top = |f: &FaceId| {
            scx_bodyq::outward_plane(&body, *f)
                .is_ok_and(|p| p.outward.z > 0.9 && p.point.z.abs() < 1e-9)
        };
        let edge = through(&body, [5.0, 10.0, 0.0]);
        let top = faces_of(&body, edge).into_iter().find(top).unwrap();
        let (mut open, mut curved) = (Vec::new(), Vec::new());
        for u in body.face(top).unwrap().uses() {
            let g = u.edge().id();
            let w = faces_of(&body, g).into_iter().find(|w| *w != top).unwrap();
            // (the plate's own edges)
            let p = edge_point(&body, g, 0.5).unwrap();
            if p.x.min(p.y) < 0.5 || p.x.max(p.y) > 9.5 {
                continue;
            }
            let flat = scx_bodyq::outward_plane(&body, w).is_ok();
            if flat { &mut open } else { &mut curved }.push((g, w));
        }
        assert_eq!((open.len(), curved.len()), (4, 2));
        (body, edge, [open, curved])
    }

    /// Issue 3436: a pad with its corners rounded is one run of flat walls and rounds. Every foot, step from
    /// one to the next and pass is paid, so a short grant or a stop ends the read wherever it falls.
    #[test]
    fn a_run_with_rounds_between_its_walls_is_paid() {
        let (body, edge, [open, curved]) = padded();
        let (doc, settings) = (Document::default(), Settings::new());
        let (runs, _) = paid(|budget, stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let set = (4.0, [4.0; 2], &Frame::WORLD);
            let feet = (&*open, &*curved);
            let (kept, left) = rounded_runs(&body, Vec3::Z, feet, &[edge], set, budget, &mut cx)?;
            let kept = kept.iter().map(|r| (r.walls.len(), r.rounds.len()));
            Ok((kept.collect::<Vec<_>>(), left.len()))
        });
        assert_eq!(runs, (vec![(4, 2)], 0));
    }

    /// Whether a blend stays clear of a rounded corner is read on the one budget passed, the search from the
    /// corner to the pick and that along the round's foot with it: a short grant is no answer.
    #[test]
    fn a_corner_a_blend_may_come_to_is_read_on_one_budget() {
        let (body, edge, [open, curved]) = padded();
        let (doc, settings) = (Document::default(), Settings::new());
        // the walls at x = 9 and y = 7, and the round between them: 3 from the plate's edge
        let at = |g: EdgeId, x: f64, y: f64| {
            edge_point(&body, g, 0.5).is_some_and(|p| (p.x - x).abs().max((p.y - y).abs()) < 1e-9)
        };
        let side = open.iter().find(|(g, _)| at(*g, 9.0, 3.5)).unwrap();
        let end = open.iter().find(|(g, _)| at(*g, 5.0, 7.0)).unwrap();
        let near = |g: EdgeId| edge_point(&body, g, 0.5).unwrap().x > 5.0;
        let round = *curved.iter().find(|(g, _)| near(*g)).unwrap();
        let asked = |walls: [Foot; 2], along: f64| {
            paid(|budget, stop| {
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let between = (&[round][..], &[edge][..]);
                corner_beyond(&body, Vec3::Z, walls, between, [along, 1.0], budget, &cx)
            })
        };
        // (square walls: their corner stays where it is on the way down)
        for (along, clear) in [(1.0, true), (2.999, true), (3.001, false), (4.0, false)] {
            for walls in [[*side, *end], [*end, *side]] {
                let (beyond, spent) = asked(walls, along);
                assert_eq!(beyond, clear, "{along}");
                assert!(spent >= 3, "{along}: {spent}");
            }
        }
    }

    /// t2's 1417W: a rational arc from -30 to 60 degrees whose first part, over 0, takes up next to nothing of
    /// its parameter: how far it reaches along x is the radius however it is written, in either sense. By
    /// thirds of the parameter it came out up to 0.134 short.
    #[test]
    fn an_arc_reaches_as_far_however_its_parameter_runs() {
        let around = |turned: bool, b: f64| {
            let (sin, cos) = (scx_num::fmath::sin, scx_num::fmath::cos);
            let to = |degrees: f64| degrees.to_radians();
            let mut poles: Vec<([f64; 3], f64)> = [
                (-30.0, 1.0),
                (0.0, cos(to(30.0))),
                (30.0, 1.0),
                (45.0, cos(to(15.0))),
                (60.0, 1.0),
            ]
            .map(|(a, w)| ([cos(to(a)) / w, sin(to(a)) / w, 0.0], w))
            .to_vec();
            let mut at = b;
            if turned {
                poles.reverse();
                at = 1.0 - b;
            }
            let (points, weights) = poles.into_iter().unzip();
            let knots = vec![0.0, 0.0, 0.0, at, at, 1.0, 1.0, 1.0];
            let knots = KnotVector::new(2, knots).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::<3>::new(knots, points, Some(weights)).unwrap(),
            ))
        };
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        for b in [0.5, 1e-5, 1e-8, 1e-9] {
            for turned in [false, true] {
                let arc = around(turned, b);
                let (far, _) = paid(|budget, stop| {
                    let from = (Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0));
                    let far = farthest(&arc, whole, from, 1e-5, budget, stop);
                    far.map_err(|why| match why {
                        CurveError::Exhausted(x) => InsertError::Exhausted(x),
                        _ => InsertError::Stopped,
                    })
                });
                let far = far.unwrap();
                assert!((far - 1.0).abs() < 1e-12, "{b} {turned}: {far}");
            }
        }
    }

    /// How far a run with rounds holds an edge it ends, its outline and how far off it is are read on the
    /// budget passed: a short grant or a stop ends each, and is no answer.
    #[test]
    fn a_run_with_rounds_is_measured_on_one_budget() {
        let (body, edge, [open, curved]) = padded();
        let (doc, settings) = (Document::default(), Settings::new());
        let foot = |x: f64, y: f64| {
            let at = Point3::new(x, y, 0.0);
            let on = |g: EdgeId| edge_point(&body, g, 0.5).is_some_and(|p| p.distance(at) < 1e-9);
            open.iter().find(|(g, _)| on(*g)).unwrap().0
        };
        // the foot at x = 9 ends that at y = 1, which runs from there to x = 1
        let beside = Reached {
            pick: foot(5.0, 1.0),
            side: open[0].1,
            foot: foot(9.0, 3.5),
        };
        let feet: Vec<EdgeId> = open.iter().chain(&curved).map(|&(g, _)| g).collect();
        let asked = |convex: bool| {
            let (read, _) = paid(|budget, stop| {
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut rounds = Vec::new();
                for &foot in &curved {
                    rounds.push(Rounded::read(&body, foot, Vec3::Z, budget, &cx)?.unwrap());
                }
                let arcs =
                    outline_rounds(&body, &rounds, (&Frame::WORLD, 1e-9), budget, &cx)?.unwrap();
                let far = [2.9, 3.1].map(|off| proved_far(&body, &feet, &[edge], off, budget, &cx));
                let [near, past] = far;
                let until = covered_until(&body, (&open, &rounds), convex, &beside, budget, &cx)?;
                Ok((arcs.len(), near?, past?, until))
            });
            read
        };
        // (convex: the wall at x = 1, square across, ends it itself)
        let (arcs, near, past, until) = asked(true);
        assert!(arcs >= 32 && near && !past, "{arcs} {near} {past}");
        assert_eq!(until, Covered::ByWalls);
        let (.., until) = asked(false);
        let Covered::To((_, along, far)) = until else {
            panic!("{until:?}");
        };
        assert!(
            (along.x + 1.0).abs() < 1e-12 && (far - 8.0).abs() < 1e-12,
            "{far}"
        );
    }

    /// A plate 200 by 20 with a hole of radius 3 through it, 0.5 from its side at y = 0 and `x` along
    /// it: the body, that side's edge and the hole's rim.
    fn holed(x: f64) -> (Brep, EdgeId, EdgeId) {
        let doc = Document::default();
        let c = |x: f64, y: f64| Point2::new(x, y);
        let p = [c(0.0, 0.0), c(200.0, 0.0), c(200.0, 20.0), c(0.0, 20.0)];
        let line = |(a, b): (&Point2, &Point2)| Segment::line(*a, *b);
        let outer = p.iter().zip(p.iter().cycle().skip(1)).map(line).collect();
        let hole = vec![Segment::circle(c(x, 3.5), 3.0, Sense::Forward)];
        let region = scx_planar::Region::new(outer, vec![hole], doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(-5.0), Length::from_mm(0.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let side = through(&body, [100.0, 0.0, 0.0]);
        let rim = body.edges().find(|e| {
            let Some(p) = edge_point(&body, e.id(), 0.3) else {
                return false;
            };
            p.z.abs() < 1e-9 && (p.distance(Point3::new(x, 3.5, 0.0)) - 3.0).abs() < 1e-9
        });
        let rim = rim.unwrap().id();
        (body, side, rim)
    }

    /// A foot 200 long 0.5 from a rim is that near wherever along it the rim lies: at one of the 17
    /// places that are read, and between two of them, where the nearest reading is 4.16 off.
    #[test]
    fn a_foot_is_as_near_between_the_places_read_as_at_them() {
        let (doc, settings) = (Document::default(), Settings::new());
        for x in [100.0, 103.125, 106.25, 41.0, 196.0] {
            let (body, side, rim) = holed(x);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            for (run, on) in [([side], [rim]), ([rim], [side])] {
                let mut far = |off: f64| far_run(&body, &run, &on, off, &mut cx).unwrap();
                assert!(far(0.499_999) && !far(0.500_001) && !far(3.0), "{x}");
                let fine = 1.0 / 1024.0;
                let near = near_run(&body, &run, &on, fine, &mut cx).unwrap();
                assert!((near - 0.5).abs() <= fine, "{x}: {near}");
            }
        }
    }

    /// Both searches are on the call's budget, charged and stopped: a short one is no answer.
    #[test]
    fn how_near_a_foot_is_is_paid_for_and_can_be_stopped() {
        let (body, side, rim) = holed(106.25);
        let doc = Document::default();
        let asked = |limit: u64, stopped: bool, far: bool| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let read = if far {
                far_run(&body, &[side], &[rim], 0.49, &mut cx).map(|far| assert!(far))
            } else {
                near_run(&body, &[side], &[rim], 0.01, &mut cx).map(|_| ())
            };
            (read, scratch.charged())
        };
        for far in [true, false] {
            let (read, work) = asked(u64::MAX, false, far);
            // more than the readings alone: one each at 3 places, or 17
            assert!(read.is_ok() && work > if far { 3 } else { 17 }, "{work}");
            let (read, _) = asked(1, false, far);
            assert!(matches!(read, Err(InsertError::Exhausted(_))), "{read:?}");
            let (read, _) = asked(u64::MAX, true, far);
            assert!(matches!(read, Err(InsertError::Stopped)), "{read:?}");
        }
    }

    /// The largest distance that holds: the one read where no less is, and the edge of what holds,
    /// to the fineness asked, where it is.
    #[test]
    fn the_largest_distance_that_holds_is_closed_on() {
        let up_to = |read: f64, edge: f64| largest(read, 1e-3, |off| Ok(off <= edge)).unwrap();
        assert_eq!(up_to(4.0, 4.0), 4.0);
        assert_eq!(up_to(4.0, 3.9995), 4.0);
        assert_eq!(up_to(0.0, 0.0), 0.0);
        for edge in [0.0, 0.25, 0.5, 3.0, 3.99] {
            let found = up_to(4.0, edge);
            assert!(found <= edge && edge - found <= 1e-3, "{edge}: {found}");
        }
        let failed = largest(4.0, 1e-3, |_| Err(InsertError::Stopped));
        assert!(matches!(failed, Err(InsertError::Stopped)));
    }

    /// A round holds a foot only where all of it is proved to lie within: an arc that leaves it between its
    /// ends is not held, one that touches it is.
    #[test]
    fn a_foot_that_bulges_out_of_a_round_is_not_held() {
        let (body, _, [open, curved]) = padded();
        let (doc, settings) = (Document::default(), Settings::new());
        let round = curved[0];
        let read = |by: f64, tol: f64, g: EdgeId| {
            paid(|budget, stop| {
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut own = Rounded::read(&body, round, Vec3::Z, budget, &cx)?.unwrap();
                own.radius += by;
                own.feet.clear();
                own.holds(&body, g, tol, budget, &cx)
            })
            .0
        };
        // (its own foot read as any other: on it, and outside a smaller one by as much)
        assert!(read(0.0, 4e-5, round.0));
        assert!(read(-1e-3, 1.1e-3, round.0));
        assert!(!read(-1e-3, 0.9e-3, round.0));
        for &(g, _) in &open {
            assert!(read(0.0, 4e-5, g));
        }
    }

    /// Row PF12540: the end face of an arm that stands on a lower hub's top, with holes through it:
    /// each edge round it is paid until the one on the hub's top is met, and all of them where there is
    /// none (the arm's free end).
    #[test]
    fn a_perforated_end_over_a_hub_is_paid() {
        let holes = [-3.0, -1.5, 0.0, 1.5, 3.0];
        let spent = |holes: &[f64], hubs: &[f64]| {
            let body = hubbed(5.0, &[40.0], holes);
            let reach = (144.0_f64 - 25.0).sqrt();
            let feet = [
                through(&body, [40.0 - reach, -5.0, 2.5]),
                through(&body, [40.0 - 0.5 * reach, -5.0, 5.0]),
            ];
            let top = through(&body, [20.0, -5.0, 10.0]);
            let side = faces_of(&body, top)
                .into_iter()
                .find(|&f| faces_of(&body, feet[0]).contains(&f))
                .unwrap();
            // the feet of the hub, or none: then no end stands on a wall
            let feet = if hubs.is_empty() { &[][..] } else { &feet[..] };
            let (doc, settings) = (Document::default(), Settings::new());
            paid(|budget, stop| {
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let past = past_ends_read(&body, (side, feet), &[top], 1e-5, budget, &cx)?;
                Ok(past.iter().map(|l| l.walls.clone()).collect::<Vec<_>>())
            })
        };
        let (past, _) = spent(&holes, &[40.0]);
        let [walls] = past.as_slice() else {
            panic!("{past:?}");
        };
        assert!(walls[0].0.x > 39.0 && walls[0].1.x > 0.9, "{walls:?}");
        let ((none, bored), (_, plain)) = (spent(&holes, &[]), spent(&[], &[]));
        assert!(none.is_empty(), "{none:?}");
        // both ends' faces are walked whole: a hole's rim is an edge or more on each
        assert!(
            bored >= plain + 2 * holes.len() as u64,
            "{bored} after {plain}"
        );
    }

    /// A run of three feet on planar walls, the third from `(10, 10)` to `end`: the walls of
    /// the block standing on the outline.
    fn third_foot_to(end: [f64; 2]) -> Option<bool> {
        let ring = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], end];
        let p = |i: usize| Point2::new(ring[i % 4][0], ring[i % 4][1]);
        let doc = Document::default();
        let outer = (0..4).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = scx_planar::Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body: Brep = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let foot = |i: usize| -> (EdgeId, FaceId) {
            let ends = [p(i), p(i + 1)].map(|q| Point3::new(q.x, q.y, 0.0));
            let e = body
                .edges()
                .find(|e| {
                    let at = e.ends().map(|v| body.vertex(v).unwrap().point());
                    ends.iter()
                        .all(|q| at.iter().any(|a| (*a - *q).length() < 1e-9))
                })
                .map(Edge::id)
                .unwrap();
            let wall = faces_of(&body, e)
                .into_iter()
                .find(|f| {
                    let n = scx_bodyq::outward_plane(&body, *f).unwrap().outward;
                    n.z.abs() < 0.5
                })
                .unwrap();
            (e, wall)
        };
        leaning_walls(
            &body,
            &[foot(0), foot(1), foot(2)],
            (Vec3::Z, &Frame::WORLD, 1.0),
            (&mut Budget::unlimited(), &Stop::new()),
        )
        .unwrap()
        .map(|(walls, _)| walls.convex)
    }

    /// t2's 1221zzZX: the third foot runs across the first wall's plane, y = 0, to
    /// `(-20, -10)`, its middle on that plane (so the pin's reading of the middle sees it on
    /// neither side): the walls have no common side, and no column is planned. Ending short of
    /// the plane, at `(-20, 5)`, every foot lies on the material side of the others.
    #[test]
    fn a_foot_across_another_walls_plane_plans_no_column() {
        assert_eq!(third_foot_to([-20.0, -10.0]), None);
        assert_eq!(third_foot_to([-20.0, 5.0]), Some(true));
    }

    /// Row PF6714: a corner whose shorter side, 10 long, leans over the other by half the zone is a
    /// right one, and by two zones an acute one, however the part is turned. Leaning away it is
    /// neither.
    #[test]
    fn a_corner_is_acute_where_it_leans_by_more_than_the_zone() {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let zone = doc.resolution().zone().mm();
        for turn in [0.0_f64, 0.4, 1.1, 2.0, 3.0, 4.5] {
            let (c, s) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
            for (lean, acute) in [
                (0.0, false),
                (0.5, false),
                (2.0, true),
                (1e5, true),
                (-2.0, false),
            ] {
                let ring = [
                    [0.0, 0.0],
                    [20.0, 0.0],
                    [20.0 - lean * zone, 10.0],
                    [0.0, 10.0],
                ]
                .map(|[x, y]: [f64; 2]| Point2::new(c * x - s * y, s * x + c * y));
                let [p, q, r, t] = ring;
                let outer = [[p, q], [q, r], [r, t], [t, p]].map(|[a, b]| Segment::line(a, b));
                let frame = Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let body = prism(&frame, outer.to_vec(), Vec::new(), [0.0, 5.0], &mut cx)
                    .unwrap()
                    .unwrap();
                let side = |a: Point2, b: Point2| {
                    let mid = Point3::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.0);
                    body.edges()
                        .find(|e| {
                            let [u, v] = [e.start().point(), e.end().point()];
                            (u + (v - u) * 0.5 - mid).length() < 1e-9
                        })
                        .unwrap()
                        .id()
                };
                let (long, short) = (side(p, q), side(q, r));
                for [a, b] in [[long, short], [short, long]] {
                    let got = closes_to_point(&body, a, b);
                    assert_eq!(got, acute, "{lean} zones, turned {turn}");
                }
            }
        }
    }

    /// t2's 1218zzAE: a refused given-back intersection is the route not taken (the chosen
    /// route's refusal then stands, `blend_uncut`), never read as an empty one, so no part is
    /// built without what lies under the wall's foot.
    #[test]
    fn a_refused_intersection_given_back_is_no_empty_one() {
        assert!(matches!(given(None), Gave::Refused));
    }

    /// Row PF6593: lines in one line are one, in as many pieces as they come, a corner of a
    /// hundredth and an arc between them are not.
    #[test]
    fn lines_that_run_on_in_one_line_are_one() {
        let through = |pts: &[[f64; 2]]| {
            let pts: Vec<Point2> = pts.iter().map(|p| Point2::new(p[0], p[1])).collect();
            let lines = pts.windows(2).map(|w| Segment::line(w[0], w[1]));
            straightened(lines, 1e-6)
        };
        let one = through(&[[0.0, 15.0], [1.0, 13.5], [2.0, 12.0], [3.0, 10.5]]);
        assert_eq!(one.len(), 1);
        assert_eq!(
            (one[0].start(), one[0].end()),
            (Point2::new(0.0, 15.0), Point2::new(3.0, 10.5))
        );
        assert_eq!(through(&[[0.0, 15.0], [1.0, 13.5], [3.0, 10.52]]).len(), 2);
        // back along itself is no line run on
        assert_eq!(through(&[[0.0, 0.0], [2.0, 0.0], [1.0, 0.0]]).len(), 2);
    }

    /// Row PF6593 (t2): a run is carried on by its own end's tangent. The point at 0.001 is within
    /// the resolution of the chord from the run's start, and made one line with the rest first it
    /// would turn the end by 0.005: at a millimetre past the start the wall would stand 0.005 off.
    #[test]
    fn a_run_is_carried_on_by_its_own_end_not_by_the_line_made_of_it() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let run = [
            Segment::line(p(0.0, 0.0), p(0.001, 0.000_005)),
            Segment::line(p(0.001, 0.000_005), p(1.0, 0.0)),
        ];
        let corners = [p(-1.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-1.0, 2.0)];
        let (ring, holes) = beyond_open_run(&run, &corners, 1e-5).unwrap();
        assert!(holes.is_empty());
        let on_box = |x: f64| {
            let near = |q: &Segment| (q.start().x - x).abs() < 1e-12 && q.start().y.abs() < 1.0;
            ring.iter().find(|q| near(q)).unwrap().start().y
        };
        assert!((on_box(-1.0) + 0.005).abs() < 1e-9, "{}", on_box(-1.0));
        assert!((on_box(2.0) + 0.000_005 / 0.999).abs() < 1e-9);
        // every point of the run within the resolution of the outline made of it
        for q in [p(0.0, 0.0), p(0.001, 0.000_005), p(1.0, 0.0)] {
            let off = ring
                .iter()
                .map(|s| {
                    let (a, d) = (s.start(), s.end() - s.start());
                    let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
                    (q - (a + d * t)).length()
                })
                .fold(f64::INFINITY, f64::min);
            assert!(off <= 1e-5, "{off}");
        }
    }

    /// The box of `x` and `y` in -5..5 over the heights `z`.
    fn slab(z: [f64; 2]) -> Boxed {
        Boxed {
            frame: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            lo: Point3::new(-5.0, -5.0, z[0]),
            hi: Point3::new(5.0, 5.0, z[1]),
        }
    }

    /// t2's review 1258T: two cuts of size 1 clear of each other in height, the protected one down
    /// from 0 and the other down from 2. A box subtracted for the other, three sizes about its
    /// edge, reaches down to -1: over a return of both heights it would take the protected cut's
    /// material, so the return is refused. A return that the other's own cut does not meet loses
    /// nothing, though the box meets it.
    #[test]
    fn a_box_subtracted_for_one_cut_is_kept_clear_of_a_protected_one() {
        let doc = Document::default();
        let cut = |top: f64| Cut {
            band: slab([top - 3.0, top + 3.0]),
            parts: vec![Hull::from(&slab([top - 1.0, top]))],
        };
        let (protected, other) = (cut(0.0), cut(2.0));
        let left = |z: [f64; 2]| {
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let at = slab(z);
            let solid = at.solid(&mut cx).unwrap().unwrap();
            let (others, kept) = ([other.clone()], [protected.clone()]);
            less_others(solid, &at, &others, &kept, 1e-5, &mut cx).unwrap()
        };
        assert!(left([-3.0, 3.0]).is_none());
        let whole = left([-3.0, 0.5]).unwrap();
        let b = whole.bounding_box().unwrap();
        assert!((b.min().z + 3.0).abs() < 1e-4 && (b.max().z - 0.5).abs() < 1e-4);
    }

    /// t2's review 1258T: circles of radius 5 about the origin through (5, 0, 0). The same circle
    /// runs on through the point where the arcs leave it opposite ways; an arc back over itself
    /// does not, nor does the circle turned 30 degrees about x, whose cylinder is square to its
    /// own plane: that is a corner.
    #[test]
    fn a_rim_runs_on_only_along_its_own_circle() {
        let turned = |a: f64| {
            let up = Vec3::new(0.0, -scx_num::fmath::sin(a), scx_num::fmath::cos(a));
            let frame = Frame::new(Point3::ORIGIN, up, Vec3::X).unwrap();
            let circle = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
            let along = up.cross(Vec3::X);
            (circle, up, along)
        };
        let (flat, up, along) = turned(0.0);
        let (tilted, tilted_up, tilted_along) = turned(core::f64::consts::FRAC_PI_6);
        let rim = |circle, up| Rim {
            circle,
            span: [0.0, 1.0],
            up,
            within: true,
            reach: 1.0,
        };
        let first = rim(&flat, up);
        let mouth = Rim {
            within: false,
            ..rim(&flat, up)
        };
        assert!(!first.runs_on(&mouth, [along, along * -1.0], 1e-5));
        assert!(first.runs_on(&rim(&flat, up), [along, along * -1.0], 1e-5));
        assert!(!first.runs_on(&rim(&flat, up), [along, along], 1e-5));
        let other = rim(&tilted, tilted_up);
        assert!(!first.runs_on(&other, [along, tilted_along * -1.0], 1e-5));
        // t2's review 1262U: nor the turned circle on a face said to be the first's, as a short
        // arc within a loose tolerance may be; the same circle stored turning the other way does
        assert!(!first.runs_on(&rim(&tilted, up), [along, along * -1.0], 1e-5));
        let (over, _, _) = turned(core::f64::consts::PI);
        assert!(first.runs_on(&rim(&over, up), [along, along * -1.0], 1e-5));
    }

    /// t2's review 1439J: a quarter of a cylinder and a wall over the same points that leans by
    /// over six degrees at the arc's middle, one weight of its lower row halved. The one is an
    /// extrusion and the other none, at weights of any size, the net's directions either way round,
    /// at the origin and far from it, the lower row's weights in one ratio to the upper's or equal.
    #[test]
    fn a_net_s_rulings_are_read_from_its_weights_ratios() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let b = core::f64::consts::FRAC_1_SQRT_2;
        let (line, arc) = (
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        );
        let net = |k: [f64; 2], lower: [f64; 3], far: f64, shear: f64, turned: bool| {
            let row = [[10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
            let point = |r: usize, c: usize| {
                let [x, y] = row[c];
                let (down, over) = if r == 0 { (0.0, 0.0) } else { (10.0, shear) };
                [x + far + over, y - far, far - down]
            };
            let weight = |r: usize, c: usize| k[r] * [[1.0, b, 1.0], lower][r][c];
            let (mut points, mut weights) = (Vec::new(), Vec::new());
            let [rows, cols] = if turned { [3, 2] } else { [2, 3] };
            for i in 0..rows {
                for j in 0..cols {
                    let (r, c) = if turned { (j, i) } else { (i, j) };
                    points.push(point(r, c));
                    weights.push(weight(r, c));
                }
            }
            let points = Net::new(rows, cols, points).unwrap();
            let weights = Net::new(rows, cols, weights).unwrap();
            let (u, v) = if turned { (&arc, &line) } else { (&line, &arc) };
            NurbsSurface::new(u.clone(), v.clone(), points, Some(weights)).unwrap()
        };
        let wall = |k: f64, lower, far, shear, turned| net([k, k], lower, far, shear, turned);
        let read = |s: &NurbsSurface<3>| super::net_is_extrusion(s, Vec3::Z, 1e-5);
        for turned in [false, true] {
            for k in [1e-14, 1.0, 1e14] {
                for far in [0.0, 1e5] {
                    let what = format!("turned {turned}, weights by {k}, {far} off");
                    for lower in [[1.0, b, 1.0], [3.0, 3.0 * b, 3.0]] {
                        assert!(read(&wall(k, lower, far, 0.0, turned)), "{what}");
                        // and not where it is sheared by more than the directions' allowance
                        assert!(!read(&wall(k, lower, far, 1e-3, turned)), "{what}");
                    }
                    let leaning = wall(k, [1.0, 0.5 * b, 1.0], far, 0.0, turned);
                    assert!(!read(&leaning), "{what}");
                }
            }
        }
        // review 1440O: rows so far apart in size that one's weights over the other's are no number
        // that holds its digits, or none at all, either row the small one
        let two = |e: i32| f64::from_bits(u64::try_from(1023 + e).unwrap() << 52);
        for [x, y] in [[54, -1020], [540, -534], [1020, -1020]] {
            for k in [[two(x), two(y)], [two(y), two(x)]] {
                for turned in [false, true] {
                    let what = format!("{x} {y}, turned {turned}, {k:?}");
                    assert!(read(&net(k, [1.0, b, 1.0], 0.0, 0.0, turned)), "{what}");
                    let leaning = net(k, [1.0, 0.75 * b, 1.0], 0.0, 0.0, turned);
                    assert!(!read(&leaning), "{what}");
                }
            }
        }
        // the reading's own roundings count over a very large net
        let far = |x: f64| {
            let points = [[x, 0.0], [x, x], [0.0, x]];
            let rows = [0.0, -10.0].map(|z| points.map(|[x, y]| [x, y, z]));
            let points = Net::new(2, 3, rows.concat()).unwrap();
            NurbsSurface::new(line.clone(), arc.clone(), points, None).unwrap()
        };
        assert!(read(&far(1e6)) && !read(&far(1e11)));
        // so far off that the points' rounding is over the resolution, a shift of that size is none
        let coarse = wall(1.0, [1.0, b, 1.0], 1e7, 5e-5, false);
        assert!(!read(&coarse));
    }

    /// Review 1441F: two rows so far apart that a plain difference of their points loses how far one
    /// lies beside the other's ruling. Such a net is declined, whichever row is first, the net's
    /// directions either way round, the weights equal or far apart; where the rulings are parallel
    /// to within the resolution and the numbers show it, it is an extrusion.
    #[test]
    fn a_ruling_s_lean_is_read_with_the_roundings_of_a_large_net() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let (line, arc) = (
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        );
        let two = |e: i32| f64::from_bits(u64::try_from(1023 + e).unwrap() << 52);
        let all = |rows: [[[f64; 3]; 3]; 2], up: Vec3, extrusion: bool| {
            for weights in [None, Some([two(540), two(-540)])] {
                for [first, second] in [[0, 1], [1, 0]] {
                    for turned in [false, true] {
                        let [n, m] = if turned { [3, 2] } else { [2, 3] };
                        let at = |i: usize, j: usize| {
                            let (r, c) = if turned { (j, i) } else { (i, j) };
                            ([first, second][r], c)
                        };
                        let each = || (0..n).flat_map(|i| (0..m).map(move |j| (i, j)));
                        let points = each().map(|(i, j)| at(i, j)).map(|(r, c)| rows[r][c]);
                        let points = Net::new(n, m, points.collect()).unwrap();
                        let weights = weights.map(|w| {
                            let w = each().map(|(i, j)| w[at(i, j).0]);
                            Net::new(n, m, w.collect()).unwrap()
                        });
                        let (u, v) = if turned { (&arc, &line) } else { (&line, &arc) };
                        let what = format!("{rows:?} {weights:?} {first} {turned}");
                        let s = NurbsSurface::new(u.clone(), v.clone(), points, weights).unwrap();
                        assert_eq!(super::net_is_extrusion(&s, up, 1e-5), extrusion, "{what}");
                    }
                }
            }
        };
        let b = core::f64::consts::FRAC_1_SQRT_2;
        let slanted = Vec3::new(b, b, 0.0);
        // the lower row's points `beside` off the line along `slanted`, by sqrt(1/2) of it
        let apart = |h: f64, beside: [f64; 3]| {
            let z = [0.0, 5.0, 10.0];
            [
                [0, 1, 2].map(|c| [beside[c], 0.0, z[c]]),
                z.map(|z| [h, h, z]),
            ]
        };
        // 3.5e-5 off at one corner, which the difference of 2^40 and 5e-5 doesn't hold
        all(apart(two(40), [0.0, 0.0, 0.00005]), slanted, false);
        all(apart(two(20), [0.0, 0.0, 0.00005]), slanted, false);
        // 1.00000031e-5 off all along, and 9.97e-6
        all(apart(two(20), [0.00001414214; 3]), slanted, false);
        all(apart(two(20), [0.0000141; 3]), slanted, true);
        all(apart(two(20), [0.0; 3]), slanted, true);
        // parallel, but `slanted` itself isn't known to 1e-5 over 2^40; along an axis it is
        all(apart(two(40), [0.0; 3]), slanted, false);
        let high = [0.0, two(40)].map(|z| [0.0, 5.0, 10.0].map(|x| [x, 0.0, z]));
        all(high, Vec3::Z, true);
        // a small net far off: what counts is its own reach, and one step of its points' numbers,
        // 2^-17 at 2^35 and 2^-16 at 2^36
        for (far, held) in [(two(35), true), (two(36), false)] {
            let row = |z: f64, x: f64| [[far, far, z], [far + 5.0, far, z], [x, far + 5.0, z]];
            all([row(0.0, far), row(10.0, far)], Vec3::Z, true);
            all([row(0.0, far), row(10.0, far.next_up())], Vec3::Z, held);
        }
    }

    /// Issue 3841: a walk round a disc's rim parted into arcs pays for each edge it reads: the exact
    /// grant serves, one less is exhausted, a stop is a stop, and the work goes with the arcs.
    #[test]
    fn a_walk_round_a_parted_rim_is_paid() {
        let doc = Document::default();
        let used = [8_u32, 16, 32].map(|n| {
            let at = |i: u32| {
                let t = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
                Point2::new(10.0 * scx_num::fmath::cos(t), 10.0 * scx_num::fmath::sin(t))
            };
            let arc = |i: u32| Segment::Arc {
                centre: Point2::new(0.0, 0.0),
                start: at(i),
                end: at(i + 1),
                sense: Sense::Forward,
            };
            let mut plain = PlainCx::new();
            let outline = (0..n).map(arc).collect();
            let cx = &mut plain.cx(&doc);
            let disc = prism(&Frame::WORLD, outline, Vec::new(), [0.0, 5.0], cx);
            let disc = disc.unwrap().unwrap();
            let top = |e: &Edge<'_>| {
                let level = |v| (disc.vertex(v).unwrap().point().z - 5.0).abs() < 1e-9;
                let level = e.ends().into_iter().all(level);
                level && faces_of(&disc, e.id()).len() == 2
            };
            let edge = disc.edges().find(top).unwrap().id();
            let asks = [crate::BlendAsk {
                edges: vec![edge],
                size: crate::Size::Radius(Length::from_mm(1.0)),
                section: scx_surface::blend::Section::Circle,
            }];
            let each = super::picks(&asks).unwrap();
            let cut = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let paid = (&mut budget, stop);
                let cut = super::rim_cut(&disc, &each[0], &asks, &each, 1.0, 1e-5, true, paid);
                (cut.map(|c| c.map(|c| c.parts.len())), budget.used())
            };
            let (whole, used) = cut(u64::MAX, &Stop::new());
            assert!(whole.unwrap().unwrap() >= n as usize);
            assert!(cut(used, &Stop::new()).0.unwrap().is_some());
            let short = cut(used - 1, &Stop::new()).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = cut(u64::MAX, &stop);
            assert!(
                matches!(stopped.0, Err(InsertError::Stopped)),
                "{stopped:?}"
            );
            assert_eq!(stopped.1, 0);
            used
        });
        assert!(
            used[2] <= 2 * used[1] + 8 && used[1] <= 2 * used[0] + 8,
            "{used:?}"
        );
        assert!(used[0] >= 8, "{used:?}");
    }

    /// Issue 3841: a tube's four rims, on planes and cylinders and on nets, each cut by a chamfer of 1:
    /// the cut keeps to the side of its circle the flat face is on, inside at the outer wall and
    /// outside at the bore. A net's wall is read only where geometry is promoted.
    #[test]
    fn a_rim_s_cut_keeps_to_the_side_of_its_circle_the_flat_is_on() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let tube = {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let of = |r: f64, cx: &mut Cx<'_>| {
                let made = scx_make::cylinder(&Frame::WORLD, mm(r), mm(10.0), cx);
                made.unwrap().body
            };
            let (outer, bore) = (of(8.0, cx), of(5.0, cx));
            let made = scx_boolean::boolean(&outer, &bore, scx_boolean::BooleanOp::Subtract, cx);
            made.unwrap().body
        };
        let nets = scx_bodyq::nurbs_twin(&tube, &[]).unwrap().body;
        // (the twin's flats are put on their planes before the route reads a rim)
        let flats: Vec<_> = (nets.faces().map(scx_brep::Face::id))
            .filter_map(|f| {
                let mut free = Budget::unlimited();
                let read = crate::flat::read_as(&nets, f, 1e-9, &mut free, &Stop::new());
                Some((
                    f,
                    read.unwrap()
                        .filter(|s| matches!(s, scx_surface::Surface::Plane(_)))?,
                ))
            })
            .collect();
        let mut plain = PlainCx::new();
        let nets = crate::flat::flatten(&nets, &flats, 1e-5, &mut plain.cx(&doc)).unwrap();
        let mut rims = 0;
        for (b, promotes) in [(&tube, true), (&nets.0, true), (&nets.0, false)] {
            for e in b.edges().filter(|e| faces_of(b, e.id()).len() == 2) {
                let edge = e.id();
                let ask = crate::BlendAsk {
                    edges: vec![edge],
                    size: crate::Size::Chamfer(crate::Chamfer::Equal(mm(1.0))),
                    section: scx_surface::blend::Section::Chord,
                };
                let rim = Rim::of(b, edge, &ask, promotes);
                let on_nets = faces_of(b, edge).iter().any(|&f| {
                    matches!(b.face(f).unwrap().surface(), scx_surface::Surface::Nurbs(_))
                });
                assert_eq!(rim.is_some(), promotes || !on_nets, "{edge:?}");
                let Some(rim) = rim else { continue };
                rims += 1;
                let at = e.start().point();
                let outer = (scx_num::fmath::hypot(at.x, at.y) - 8.0).abs() < 1e-9;
                assert_eq!(rim.within, outer, "{edge:?}");
                let [near, far] = if outer { [7.0, 8.0] } else { [5.0, 6.0] };
                let points = rim.parts(1e-5).into_iter().flat_map(|h| h.points);
                for p in points {
                    let r = scx_num::fmath::hypot(p.x, p.y);
                    // (an outer arc is held within its end tangents, an eighth of a turn at most)
                    let tip = (far + 1e-4) / scx_num::fmath::cos(core::f64::consts::FRAC_PI_8);
                    assert!(near - 1e-4 <= r && r <= tip, "{edge:?}: {r}");
                    let depth = if at.z > 5.0 { 10.0 - p.z } else { p.z };
                    assert!((-1e-9..=1.0 + 1e-4).contains(&depth), "{edge:?}: {depth}");
                }
            }
        }
        assert_eq!(rims, 8);
    }
}
