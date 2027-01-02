// Written for solidcorex. Apache-2.0.
//! An edge whose new ends have passed each other, and that stays an edge of its two faces (row `PF13144`).
//!
//! A cylinder stands on a box and hangs over its front, and the hollow edge between the front and the
//! cylinder's underside has a chamfer. The front meets the cylinder in a short upright edge at each side, from
//! the box's top down to the chamfer's foot: beside it the front has a notch. A wall moves the top down by more
//! than the chamfer's foot, and past `f / sqrt 2` the top stands below the foot. The upright edge then runs from
//! the top up to the foot: the front has an ear there, inside the cylinder, where it had a notch outside it. No
//! face has lost or found a neighbour, so this is no flip ([`super::flip`]).
//!
//! Which of the two it is, is told by the solid round the edge. At each end three faces meet, and what is solid
//! there is a formula of the sides of the three surfaces a point is on, read from which of the three edges are
//! convex ([`Corner::solid`]). Past the third face the solid may be bounded by one of the edge's two faces alone:
//! above the box's top the front is no more and the post goes on, below the chamfer's foot the front alone goes
//! on. Where one face goes on past the one end and the other past the other end, the two still cross once the
//! ends have passed, and the edge has turned over. Where the same one goes on past both, or a third face cuts
//! both off (the next wall of a bar, at a fold of its roof), the edge's faces part and it flips.
//!
//! The corners alone do not tell it. Between the ends that passed, where the point is past both third faces, the
//! four faces can leave the piece between `w` and `a`, or close over it, and then the two third faces meet and it
//! flips. No look at the four planes tells which: a bar whose slanted wall moves out past a fold of its roof has the
//! planes of this notch, solid and air changed about, and there the wall runs on under the roof's next run and the
//! edge is gone. What is asked for decides. A shell's cavity is as deep in the solid as the wall is thick: the face
//! `s` bounds the solid outside `a` alone and `t` outside `w` alone, so a point behind the moved `w` and `a` is that
//! deep below all four, and belongs to the cavity. So only a body offset inward whole is asked
//! ([`super::Moves::inset`]), at a hollow edge, where `w` and `a` go equally far and `s` and `t` as far or not at all
//! (an opening). Where faces are moved, they run on over each other, and the edge flips.
//!
//! A round in the chamfer's place touches the front, and its edge there is neither convex nor hollow. It is taken
//! as what the round is a little way off: hollow where the round bends out of the solid from the front, convex where it bends
//! into it, told by the two curves the third face cuts them in.
//!
//! Only an edge on a curve without a period is asked. Only the corners' own faces are read. What the edge runs into further on is for the checks of the body built.

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::CurveError;
use scx_num::budget::Exhausted;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::flip::corner;
use super::{LocalError, Work, absent};

/// What is solid at a corner of three faces `w`, `a` and `s`.
#[derive(Clone, Copy, Debug)]
struct Corner {
    /// Whether the edges `w a`, `w s` and `a s` are convex.
    convex: [bool; 3],
    /// Whether the edge `w a` runs from the corner on the solid's side of `s`.
    within: bool,
}

impl Corner {
    /// Whether a point is solid that is on the solid's side of `w`, `a` and `s`, or not.
    const fn solid(self, w: bool, a: bool, s: bool) -> bool {
        match self.convex {
            [true, true, true] => w && a && s,
            [false, false, false] => w || a || s,
            // Two convex edges and a hollow one: the third face cuts what the two hollow ones make.
            [false, true, true] => s && (w || a),
            [true, false, true] => a && (w || s),
            [true, true, false] => w && (a || s),
            // Two hollow and a convex one.
            [true, false, false] => s || (w && a),
            [false, true, false] => a || (w && s),
            [false, false, true] => w || (a && s),
        }
    }
}

/// The four quarters round an edge between `w` and `a`: whether a point is on the solid's side of each.
const QUARTERS: [(bool, bool); 4] = [(false, false), (false, true), (true, false), (true, true)];

impl Corner {
    /// Whether `w` and `a` gone on past `s`, as they bound the solid beside their edge, make another body than the
    /// three do, for a face that passes the corner out of the solid (`out`) or into it: more is added out there, or
    /// less is cut away in there.
    fn runs_on(self, out: bool) -> bool {
        let edge = |w: bool, a: bool| if self.convex[0] { w && a } else { w || a };
        QUARTERS.iter().any(|&(w, a)| {
            [false, true].into_iter().any(|s| {
                let (on, given) = (edge(w, a), self.solid(w, a, s));
                if out { on && !given } else { given && !on }
            })
        })
    }
}

/// The one of an edge's two faces that goes on past an end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum On {
    W,
    A,
}

impl Corner {
    /// The face that alone bounds the solid past `s`; `None` where both do or neither.
    fn goes_on(self) -> Option<On> {
        let past = |side: fn(bool, bool) -> bool| {
            (QUARTERS.iter()).all(|&(w, a)| self.solid(w, a, !self.within) == side(w, a))
        };
        if past(|w, _| w) {
            Some(On::W)
        } else if past(|_, a| a) {
            Some(On::A)
        } else {
            None
        }
    }
}

/// Whether an edge between `w` and `a` with these corners, its ends passed, is an edge of the two still.
fn turned([c, d]: [Corner; 2]) -> bool {
    // Both corners read one solid beside the edge as it was.
    let alike = (QUARTERS.iter()).all(|&(w, a)| c.solid(w, a, c.within) == d.solid(w, a, d.within));
    alike
        && matches!(
            (c.goes_on(), d.goes_on()),
            (Some(On::W), Some(On::A)) | (Some(On::A), Some(On::W))
        )
}

impl Work<'_, '_> {
    /// Whether edge `e` of the faces `[w, a]`, whose new ends have passed each other, is an edge of the
    /// two still, turned over (module docs). `false` where its corners do not tell it.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent; an entity the body lacks.
    pub(super) fn turned_over(
        &mut self,
        e: EdgeId,
        faces: [FaceId; 2],
        ends: [VertexId; 2],
    ) -> Result<bool, LocalError> {
        if !self.moves.inset || faces[0] == faces[1] || ends[0] == ends[1] {
            return Ok(false);
        }
        super::joints::turn(1, self.budget, self.stop)?;
        let mut read = [None; 2];
        for (at, v) in read.iter_mut().zip(ends) {
            *at = self.corner_of(e, faces, v)?;
            if at.is_none() {
                return Ok(false);
            }
        }
        let [Some((c, s)), Some((d, t))] = read else {
            return Ok(false);
        };
        let [w, a] = faces;
        Ok(!c.convex[0] && turned([c, d]) && self.all_in([w, a, s, t]))
    }

    /// Whether `w` and `a` go into the solid equally far, and `s` and `t` as far or not at all.
    fn all_in(&self, [w, a, s, t]: [FaceId; 4]) -> bool {
        // How far a face goes into the solid, below 0 out of it.
        let deep = |f: FaceId| match self.moves.along.get(&f) {
            Some(&by) if by != 0.0 => self.solid_behind(f).map(|b| if b { -by } else { by }),
            _ => Some(0.0),
        };
        let Some(by) = deep(w).filter(|by| *by > 0.0) else {
            return false;
        };
        deep(a) == Some(by)
            && [s, t]
                .into_iter()
                .all(|f| deep(f).is_some_and(|d| d == 0.0 || d == by))
    }

    /// Whether the faces `[w, a]` of edge `e` can run on past its end `v` where the face `by` passes that
    /// ([`super::onward`]): another body than the one of the three faces there. Where one of the two moves as well that is
    /// so only at a corner of three convex edges or three hollow ones, the end of a step: behind a valley nothing was
    /// left to run on there before either. `false` where its corner does not tell it.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent; an entity the body lacks.
    pub(super) fn can_run_on(
        &mut self,
        (e, faces): (EdgeId, [FaceId; 2]),
        v: VertexId,
        by: FaceId,
    ) -> Result<bool, LocalError> {
        super::joints::turn(1, self.budget, self.stop)?;
        let was = self.body.face(by).ok_or_else(|| absent(by.into()))?;
        let planes = self.by_a_plane(was.surface())?.zip(self.flat_side(by)?);
        let Some((((from, _), _), ((to, _), _))) = planes else {
            return Ok(false);
        };
        let Some(n) = self.outward(by, from)? else {
            return Ok(false);
        };
        let Some((corner, _)) = self.corner_of(e, faces, v)? else {
            return Ok(false);
        };
        let step = corner.convex.iter().all(|c| *c == corner.convex[0]);
        let still = !faces.iter().any(|f| self.new.contains_key(f));
        Ok((step || still) && corner.runs_on((to - from).dot(n) > 0.0))
    }

    /// [`Self::turned_over`] for the faces round `e` as listed.
    pub(super) fn stays_an_edge(
        &mut self,
        e: EdgeId,
        faces: &[FaceId],
        ends: [VertexId; 2],
    ) -> Result<bool, LocalError> {
        match *faces {
            [w, a] => self.turned_over(e, [w, a], ends),
            _ => Ok(false),
        }
    }

    /// The corner at the end `v` of edge `e` between `[w, a]` and its third face; `None` where it is not one of three faces that
    /// each cross the edge or bend off it.
    fn corner_of(
        &mut self,
        e: EdgeId,
        [w, a]: [FaceId; 2],
        v: VertexId,
    ) -> Result<Option<(Corner, FaceId)>, LocalError> {
        let vertex = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        // No walk round a crowded corner: it is not one of three faces.
        if vertex.edges().take(4).count() != 3 {
            return Ok(None);
        }
        let Some((s, on_w, on_a)) = corner(self.body, e, v, [w, a])? else {
            return Ok(None);
        };
        let Some(Bend::Sharp(convex)) = self.bend(e)? else {
            return Ok(None);
        };
        let (Some(first), Some(second)) = (self.bend(on_w)?, self.bend(on_a)?) else {
            return Ok(None);
        };
        let at = vertex.point();
        let Some((run, bent)) = self.leaves_bending(e, v)? else {
            return Ok(None);
        };
        // A face `s` that touches `f` along its edge there, with the curve it cuts the third face in.
        let mut touching = |f: FaceId, along: EdgeId| -> Result<Option<(bool, bool)>, LocalError> {
            let (Some((to, off)), Some(n)) = (self.leaves_bending(along, v)?, self.outward(f, at)?)
            else {
                return Ok(None);
            };
            let out = off.dot(n) - bent.dot(n);
            // Told apart by more than the rounding of the two.
            let sure = out.abs() > EFF_ZERO_RAD * (off.length() + bent.length());
            Ok((sure && to.cross(run).length() <= EFF_ZERO_RAD).then(|| {
                let hollow = out > 0.0;
                (!hollow, (to.dot(run) > 0.0) == hollow)
            }))
        };
        let (first, second, within) = match (first, second) {
            (Bend::Sharp(first), Bend::Sharp(second)) => {
                let Some(n) = self.outward(s, at)? else {
                    return Ok(None);
                };
                let out = run.dot(n);
                if out.abs() <= EFF_ZERO_RAD {
                    return Ok(None);
                }
                (first, second, out < 0.0)
            }
            (Bend::Smooth, Bend::Sharp(second)) => match touching(w, on_a)? {
                Some((first, within)) => (first, second, within),
                None => return Ok(None),
            },
            (Bend::Sharp(first), Bend::Smooth) => match touching(a, on_w)? {
                Some((second, within)) => (first, second, within),
                None => return Ok(None),
            },
            (Bend::Smooth, Bend::Smooth) => return Ok(None),
        };
        let convex = [convex, first, second];
        Ok(Some((Corner { convex, within }, s)))
    }

    /// The unit run of edge `e` from its end `v`, and how it bends there (its second derivative by length).
    fn leaves_bending(&self, e: EdgeId, v: VertexId) -> Result<Option<(Vec3, Vec3)>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return Ok(None);
        };
        let start = geom.ends[0] == v;
        let jet = if start {
            curve.jet::<2>(interval.min(), Approach::Above)
        } else {
            curve.jet::<2>(interval.max(), Approach::Below)
        };
        let [d, dd] = jet.d;
        let speed = d.length();
        if speed.is_nan() || speed <= 0.0 {
            return Ok(None);
        }
        let run = d * (1.0 / speed);
        let bent = (dd - run * dd.dot(run)) * (1.0 / (speed * speed));
        Ok(Some((if start { run } else { -run }, bent)))
    }

    /// Whether edge `e` is convex or hollow all along, or its faces touch along it.
    fn bend(&mut self, e: EdgeId) -> Result<Option<Bend>, LocalError> {
        match convex_along(self.body, e, EFF_ZERO_RAD, self.budget, self.stop) {
            Ok(ConvexAlong::Convex) => Ok(Some(Bend::Sharp(true))),
            Ok(ConvexAlong::Concave) => Ok(Some(Bend::Sharp(false))),
            Ok(ConvexAlong::Tangent) => Ok(Some(Bend::Smooth)),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                Err(CurveError::Exhausted(Exhausted { limit }).into())
            }
            Ok(_) | Err(_) => Ok(None),
        }
    }
}

/// How two faces meet along their edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Bend {
    /// In a convex edge, or a hollow one.
    Sharp(bool),
    /// Tangent all along.
    Smooth,
}

#[cfg(test)]
mod tests {
    use super::{Corner, turned};

    const fn corner(convex: [bool; 3], within: bool) -> Corner {
        Corner { convex, within }
    }

    /// A face that goes out past the end of a step finds more on the planes run on than on the step, one that goes in
    /// finds no less. Behind a valley, and at the mirror of each with solid and air changed about, it is the other way.
    #[test]
    fn faces_run_on_past_a_step_one_way_and_past_a_valley_the_other() {
        for (convex, out) in [
            ([true, true, true], true),
            ([true, true, false], false),
            ([true, false, true], false),
            ([false, false, false], false),
            ([false, false, true], true),
            ([false, true, false], true),
        ] {
            let corner = corner(convex, true);
            assert!(corner.runs_on(out) && !corner.runs_on(!out), "{convex:?}");
        }
    }

    /// The front `w` and the post `a`: the box's top at one end, the chamfer at the other. In either order of
    /// the ends and of the two faces the edge turns over.
    #[test]
    fn a_notch_beside_a_post_becomes_an_ear() {
        // the front and the post are hollow, the front and the top convex, the post and the top hollow
        let top = corner([false, true, false], true);
        // the front and the chamfer are hollow, the post and the chamfer convex
        let foot = corner([false, false, true], true);
        let other_way = |c: Corner| corner([c.convex[0], c.convex[2], c.convex[1]], c.within);
        for ends in [[top, foot], [foot, top]] {
            assert!(turned(ends));
            assert!(turned(ends.map(other_way)));
        }
    }

    /// The solid and the air changed about.
    #[test]
    fn the_same_groove_in_a_block_turns_over_too() {
        let top = corner([true, false, true], false);
        let foot = corner([true, true, false], false);
        assert!(turned([top, foot]));
    }

    /// A bar's end wall `w` and the last run `a` of its roof, from a fold where the roof gets steeper to the next
    /// wall. That wall cuts both off: past the fold the end wall meets the run before, and `w` and `a` part. So
    /// for a pocket of that shape.
    #[test]
    fn a_wall_that_cuts_both_faces_off_parts_them() {
        for bar in [true, false] {
            let fold = corner([bar, bar, !bar], !bar);
            let next = corner([bar; 3], bar);
            assert!(!turned([fold, next]));
            assert!(!turned([next, fold]));
        }
    }

    /// A prism's short wall between two slanted sides: every edge convex, and past the sides' meeting the wall
    /// and the bottom part. So for the pit of its shape.
    #[test]
    fn a_wall_whose_neighbours_meet_flips() {
        for convex in [true, false] {
            let end = corner([convex; 3], convex);
            assert!(!turned([end, end]));
        }
    }
}
