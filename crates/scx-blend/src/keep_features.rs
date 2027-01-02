// Written for solidcorex. Apache-2.0.
//! A feature standing inside a round's band is kept (row `PT202`, the pin's
//! `blend/fillet_executive/session/keep_features.rs`, the SolidCraft fork's WR-703).
//!
//! A boss or a cut whose footprint is an inner loop of a face a round rolls on, lying whole in
//! the strip of that face the round takes (its band), stays: the round is built as if the
//! feature were not there, a cut's walls go on down to the round, and a boss's walls are
//! continued down from its footprint to the round: along the face's normal, or, where one
//! leans, each on its own surface (row `PF6778`, below).
//!
//! **The pin's method** (`FilletSession::keep_features_in_bands`): the round's sheet is built
//! along the whole edge; each sheet face is sectioned by each feature wall (a boss's walls
//! swept down from its footprint first), the pieces bounded by one feature's creases alone go,
//! and the kept sheet is imprinted on the body, the faces it encloses deleted, and the sheet
//! and the continued walls sewn in.
//!
//! **Here**, the same solid by the Boolean, as [`crate::crease`] replaces the pin's sheet trim
//! at creases. With `B` the body, `B0` the body with the features' faces deleted (the
//! footprint loop dropped, [`scx_local::delete_faces`]: no geometry is computed) and `R0` the
//! blend of `B0`:
//!
//! - a cut is kept by `R0 \ V`, `V` the cut's void `B0 \ B` run on out of the material past its
//!   mouth ([`opened_void`]): the round trimmed at the cut's own walls. (Until row PF7372 it was
//!   `R0 ∩ B`, whose operands share the support: where the mouth came near the contact line the
//!   Boolean met two tangent curves on one surface, and refused at some places of the mouth's
//!   first vertex.)
//! - a boss is kept by `R ∪ (B ∩ C)`, with `C` the footprint swept along the face's normal
//!   from past the reaching rounds' faces to past the body: the boss and the column under its
//!   footprint, the pin's continued walls.
//!
//! The pieces of the pin (sections, piece classification, imprint, deletion and sewing) are
//! the Boolean's; none is written twice.
//!
//! **Decided before the blend** ([`ahead`]), on the pin's step 1 and the band's closed form:
//! an asked edge whose round is the same in every section (of one size; a law's is read as
//! below), either straight between two faces each a plane or a cylinder about a line along it,
//! or a closed circle on a plane square to its axis whose other face turns about that axis
//! (a rim), or an arc of such a rim for cuts on a cylinder under a convex blend of one size.
//! On the support, a loop holding no asked edge whose rim edges are all concave (a boss) or
//! all convex (a cut), its faces cut off from the rest of the body by the rim, or a cut that runs
//! on through the body to other mouths, each told a hole in its face (row `PF8643`: its void goes
//! from mouth to mouth, and each is run out); a support that is a net proved a plane or a cylinder
//! is read as that where geometry promotion is on (row `PF8157`); the footprint
//! lies strictly inside the band ([`crate::trace::contact`] at the edge gives the contact).
//! The band is read on its closed form, as slabs measured exactly from the footprint's curves
//! (lines, circles, ellipses, NURBS of positive weights by their control polygons): on a
//! plane, for a straight edge strictly between its ends and between the edge and the contact
//! line, for a rim strictly between the edge's circle and the contact's; on a cylinder along
//! a straight edge, between its ends and on the far side from the axis of the plane through
//! the edge and the contact ruling (the arc between them); on a cylinder or cone about a
//! rim's axis, between the heights of the edge's circle and the contact's (PF1076). For a
//! rim arc the mouth must also lie on the arc's side of its chord, clear of both ends. A law's
//! band on a plane keeps a footprint between the edge's ends that starts, across from the
//! edge, inside the law's greatest width over the footprint's span along the edge (a bound
//! from the law's certified range there) and runs on past the contact line as it likes:
//! astride the contact line, as the pin's sections keep it whatever the size (PF1076; where
//! the band misses the footprint the Boolean's set is the blend's). A boss astride a convex
//! constant round's contact line, its near side inside the strip, is kept the same way, whole
//! on its column (row PF5551, the pin's figure at 6ead6f50ca); a cut astride it, or anything
//! astride a convex chamfer's, takes the blend as it is. Across a convex rim's contact circle, under
//! [`crate::WallFoot::Stop`], an upright boss is kept so too, beside a round or a chamfer, wherever
//! round the axis it stands, one that holds the axis among them (row PF9334). Where the rim's faces or
//! the boss's are nets, the boss is left to the insert, chosen here before the blend: it fills under it
//! or is refused ([`crate::gap_under`]). One that touches the contact circle is told by the same tests as
//! one across it. Any other law's band (on a rim, on a curved support, or along an edge
//! `LawWidth` does not read) is read per footprint as the band of the round of the law's
//! greatest value over the footprint's span (along a straight edge, or of angle about a rim's
//! axis; [`widest`]: the band widens with the size), its contact read at the edge as for one
//! size, and keeps a footprint whose near side, towards the edge, lies inside it, its far side
//! running on as it likes (on a cylinder along the edge: some of it inside the arc), the
//! pin's sections keeping it whatever the size (PF1076). Where that reading is wider than the
//! law's band at the footprint, the footprint takes the Boolean's set, which is the blend's
//! where the band misses it. On a curved support only a cut is kept (the pin's sections keep a cut on any support, and the
//! Boolean here does the same). A boss stands only on a plane. One whose walls keep inside its
//! footprint's column (planes and cylinders along the normal, cones about it narrowing away
//! from the face, capped by planes square to it) is put back by that column; one leaving it
//! (widening, leaning out or overhanging) whose faces lie on its side of the support's
//! plane (`stands_above`) is put back by a column that is the footprint's below the plane and, above it, a
//! prism holding the boss's boxes, so the boss stands whole on its walls continued down from
//! the footprint, as the pin's (PF1076).
//!
//! **Cuts that touch the contact line** (row `PF7372`). A cut in a convex constant round's
//! strip whose mouth comes to the contact line within the zone, or past it by up to two, is
//! kept as one inside is ([`Band::reaching`]): the round's rail would meet the mouth in one
//! tangent point, and the trim, which joined the two there, left the hole's wall standing
//! through the round (0.0636 mm3 short for a hole r 0.5 in a shaft r 20 under a round r 2). A
//! NURBS footprint is read by its curve's own extremes, not its control polygon's, so where
//! its first vertex or its knots lie does not change the answer. The pin refuses these.
//!
//! **Sides that lean** (row `PF6778`, Brett D113). Under a convex blend with
//! [`crate::WallFoot::Stop`], a boss one of whose walls does not run along the support's normal
//! has every wall carried on below its foot on that wall's own surface, clipped to the part:
//! `R ∪ (B ∩ D)`, with `D` the boss alone (the body less `B0`) and the face it was cut off by
//! moved down past the round ([`scx_local::move_faces`]), of `B ∩ D` the piece the boss stands
//! on. A bore down to the face the boss stands on ends there: what lies below its floor stays. So
//! no crease is left at the foot, and free walls follow the rule of those that run off
//! the part (row `PF6516`). Where the walls meet each other before the round closes them
//! (a cone's apex in the cut), the boss is refused, [`KeepError::SidesDoNotClose`], and where they are
//! not proved to keep clear of each other, [`KeepError::SidesNotTold`]. The pin
//! goes on straight down here for walls leaning up to its angular tolerance, and along the
//! walls where the round's contact line runs into the foot, so its result jumps between the
//! two as the round grows; its own source calls the first a stand-in. A concave round and a
//! blend cut under the walls keep the footprint's column.
//!
//! **Curved sides** (row `PF7036`). The same holds for a ball's, a ring torus's and a net's side.
//! A net goes on over its own domain first; past the domain's end it goes on along the rows' end
//! tangents, and there *the tangents define the shape*: the drawing says nothing below a net's
//! end. A net that is proved to be a cylinder or the like goes on as that surface, unless
//! promotion is off. The carried boss meets the part less its bosses, grown above the support
//! ([`boss_and_under`], row `PF7357`), so each side is one face. Each side is proved clear of itself
//! ([`crate::side_strip`]) and of every other. A side with no such continuation (one that ends
//! above the blend, a procedural one, tangents that meet above it) is refused by name, never cut
//! under. The boss is carried `9/8` of the way the blend needs, so sides that meet between the two
//! are refused though they close below the blend, except where the depth they meet at is read in
//! closed form ([`sides_meet`]). The footprint is read by its own arcs, not by the curves they
//! are cut from, and walls that are upright each but cross along a leaning line count as leaning.
//!
//! **A boss across a cut's mouth** (scx issue 2834). Under a concave round's fill a loop may have
//! rim edges of both kinds: a boss's foot, and the mouth of the cut it stands across. Kept by
//! `(R0 \ M) ∪ D`, with `M` the cut's void run on up through the fill from the part of its mouth the
//! boss leaves open ([`open_beside`]), and `D` the boss alone. So the cut stays open under the
//! boss, and where the boss is lower than the fill, the fill lies on it. A bore down the boss is a cut of its own, or
//! is opened with the cut where it comes out over that one's mouth ([`bore_ends`]). Where the pair is not kept so (a
//! boss that leans and is lower than the fill, or has a bore through its side), the blend is made with the two on the
//! body only where the fill is told to keep off the open mouth ([`mouth`]): over it the insert would close it or count
//! part of the fill twice, so that is refused. Off the mouth the fill may still stand in a hole of the boss, which is
//! watched ([`across_clear`]).
//!
//! **Once only** (row `PF9565`, Brett). A boss's walls end where they first meet the round. Further
//! down a round is steeper than a leaning wall, or turns back under an upright one where the edge's
//! other face leans in, and the walls carried on would come out of it again: that piece is joined to
//! the boss nowhere and is not kept. It is told by the regions of what the boss puts back past the
//! round, never by size: the boss keeps the region it stands in. Two that only touch, along a line
//! or in a point, are two, and so are two joined by less than the resolution. So where the round grows until the two
//! run into one, the whole of it is the boss's again, and the volume steps there (by 2.7 mm³ on
//! the user's part, past r 15.4815). A cut carried up through a fill is held to the same: fill it
//! would meet again past the air above its mouth stays.
//!
//! **A hole in an earlier round** a blend rolls onto ([`rolled`], row `PF11545`) is on no face of the edge
//! and is kept as a cut under a fill is, under a blend that adds and under one that takes away.
//!
//! Anything else (a boss on a curved support, or one
//! reaching below its support's plane) takes the blend as it is, which refuses a footprint in
//! the band as [`InsertError::Consumed`]; the pin refuses a boss on a curved support too
//! (`WallsNotUpright`).
//!
//! **A concave edge**: its round only adds material, so a boss in its band, or on the face the edge ends
//! on ([`at_end`], row `PF10803`),
//! stands through the round, `R` with the boss as it stands put back ([`alone`]; `R ∪ (B ∩ C)` as above where a
//! bore runs through it into the rest of the body), whether its top clears the fill or the
//! fill covers it in part (ruled 12-05: one re-apply rule for every kept boss; where the fill
//! covers the boss's foot, the fill meets the boss's walls in a sharp edge, not a ball rolled
//! over the boss). A cut on a plane is never sealed by the fill: it goes straight up from its
//! mouth along the support's normal, or along its own straight walls, through the fill, open to the outside, as `R0 \ (C \ B)` with `C` its footprint's
//! prism through the body and, on the fill's side, just past the fills of the rounds rolling on its support ([`Through`], row `PF2614`; the
//! pin sections those rounds' sheets by a cut's walls whatever lies past them, and no other
//! round's: a round across the air the hole opens into keeps its fill, row `PF5094`). A constant
//! round's through cut astride its contact line, its near side inside the strip, is kept the
//! same way (row `PF2660`): the walls section the sheet wherever they cross it, so the set is
//! the round less its fill over the part of the footprint short of the contact line. Both hold blind or
//! through, however the cut's walls lean below the mouth (row `PF7800`, pin #37081); where
//! they go out past the footprint, what the deletion of the cut filled is taken away as well.
//! A bore that crosses the corner, its walls the same stored ones at a mouth in the edge's other face,
//! goes on along its own axis instead, one prism for both mouths, whichever of them the band reaches
//! ([`across_corner`], row `PF8843`), a cut with one mouth whose walls there run along one line goes on along
//! that too ([`own_run`], scx issue 4036), refused where it meets the part before it is out of the fill, and so does one whose other mouth is in a tube's end or anywhere else on its
//! line, facing it ([`opposite`], row `PF8899`); one whose walls are not straight, or that reaches the fill
//! at a mouth it leans to with a wall that stays a spline, is refused,
//! [`KeepError::BoreNotCarried`].
//! A cut whose mouth lies whole in the prism of one in the edge's other face is opened by that one and has no
//! prism of its own (row `PF8696`: a hole through the floor under a leaning wall that nicks the wall too).
//! A boss's own bores, in its top, go on up through a fill that covers the boss in the same way
//! (row `PF8695`), and may run on through the body. A hole in its side, or in an end that is not flat, is
//! opened by nothing: where the fill stands in it, that is refused as below ([`mouths_open`]).
//! Under a round that takes material away too, the boss's sides go on down to that round, on their own
//! surfaces where they lean, and its bores up through the fill, whichever edge is asked first
//! ([`one_of_two`], scx issue 3805).
//! A cut whose support is curved, or whose rim is no line of segments, is refused as
//! [`KeepError::SealedCut`], naming the cut and the asked edge: a closed cavity is not the kept
//! feature. A boss astride the contact line is kept as one inside the strip.
//!
//! **What stands in a cut** (row `PF12377`), a peg in a hole or a rib across it, is made of the cut's own
//! faces, and what of it stands out of the cut's mouths is no part of `B0`: it is put back as it stands,
//! `∪ (B \ B0)`, all of it ([`standing_out`]). A blend that takes material away and comes near what is
//! missing of it is refused ([`KeepError::StandsInCut`]): `R0 \ V` would cut the peg off. That refusal looks
//! at what stands out of the mouth alone and is no guard for every contact line that crosses the bore: a
//! convex blend that ends across the bore still cuts a notch in the peg (row `PF12511`).
//!
//! **A hole that ends inside a boss** (scx issue 4047) is told by neither: no face of the boss bounds it, and
//! its mouth is on the part's other side. It is taken off before the blend and cut again after it, or, where it
//! cannot be taken off whole, the air of it inside the boss is ([`pocket`]).
//!
//! **Differs from the pin.** The pin refuses a boss whose walls lean past the fillet's angular
//! tolerance (30 and 45 degrees in its tests, and a cone widening 26.6); here a boss is kept
//! at any lean, on its own sides (above). That refusal is the tolerance cap of the pin's normal test, not a limit of
//! the result. On a rim the pin keeps a hole but loses its void (its volume is the round's
//! without the hole) and refuses a boss (`RoundNotSewn`); in a concave round's band it loses
//! a boss standing through the fill. Here each is its closed form (the tests in
//! `tests/keep_features.rs`).

use core::convert::Infallible;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqDefect, BodyqError, PointClass};
use scx_boolean::{BooleanError, BooleanOp, Membership, NoItems, boolean, merge};
use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeShape, Entity, FaceId, FaceSide, Origin, UseGeom};
use scx_check::{Finding, Undecided};
use scx_curve::{Curve, Curve2, Meeting};
use scx_local::LocalError;
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Place, Region, RegionBooleanError, RegionOp, Segment};
use scx_surface::{Aim, CurveSurfaceHit, Surface, curve_surface_gap, intersect_curve};

use crate::corner::BlendOptions;
use crate::edge_reach::{Found, Framed, Piece};
use crate::insert::{reported, step_within};
use crate::plan::{Bend, Character};
use crate::retried::Retried;
use crate::straight_on::{noted, reading, within_budget};
use crate::{BlendAsk, Blended, Chamfer, InsertError, MadeFace, Size, TraceError};

mod alone;
mod at_end;
mod near;
mod pocket;
mod rolled;

use alone::Alone;
use near::{Met, Near};

/// How many entities one unit of work reads, a unit being about a microsecond.
const READ_PER_UNIT: u32 = 16;

/// The most units a loop enclosed in one go may come to ([`Walk::is_outer`]): some 4 ms of straight uses. A
/// loop past it is not read.
const LOOP_MOST: usize = 4096;

/// How many stored poles of a loop's pcurves make a unit. The enclosure reads the poles twice and the weights
/// twice, so this is a quarter of [`READ_PER_UNIT`].
const POLES_PER_UNIT: usize = 4;

/// How many enclosures of parts of its curved pcurves a loop may take, some 40 ms: a thin loop is cut again
/// and again until the sign of its area shows, for seconds where it is long. A loop past it is not read.
const PARTS_MOST: usize = 4096;

/// The units of one such enclosure, a refined one of a cubic taking some 10 us.
const UNITS_PER_PART: u64 = 8;

/// The units of what enclosing `l` reads whatever comes of it: one for each use, and its pcurves' stored
/// poles, those of a curve seen through a chart too, whatever part of them the use takes. `None` past
/// [`LOOP_MOST`], the poles of a loop of more uses than that not counted.
fn loop_work(l: &scx_brep::LoopRecord) -> Option<usize> {
    if l.uses.len() > LOOP_MOST {
        return None;
    }
    let poles: usize = l.uses.iter().map(|u| poles(&u.geom)).sum();
    Some(l.uses.len() + poles.div_ceil(POLES_PER_UNIT)).filter(|work| *work <= LOOP_MOST)
}

/// How many poles a use's image is stored with, those of the curve on a chart too.
fn poles(image: &UseGeom) -> usize {
    match image {
        UseGeom::Pcurve { curve, .. } => match curve {
            Curve2::Nurbs(n) => n.points().len(),
            Curve2::OnChart(on) => match on.curve() {
                Curve::Nurbs(n) => n.points().len(),
                _ => 0,
            },
            _ => 0,
        },
        UseGeom::Point(_) => 0,
    }
}

/// The poles the pcurve of `u` stores, those of a curve seen through a chart too, whatever part of them the
/// use takes.
pub(crate) fn stored(u: &scx_brep::EdgeUse) -> usize {
    poles(&u.geom)
}

/// Whether a loop is an outer one, as [`Walk::is_outer`] reads it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Outer {
    /// What [`scx_brep::LoopRecord::is_outer`] says.
    Read(Option<bool>),
    /// Past [`LOOP_MOST`] or [`PARTS_MOST`]: nothing is known of it.
    Unread,
}

impl Outer {
    /// What is known: `None` where it is not read, or read and not told.
    const fn told(self) -> Option<bool> {
        match self {
            Self::Read(outer) => outer,
            Self::Unread => None,
        }
    }
}

/// A walk over a body's entities that does nothing dearer than read them: a unit of `budget` for each
/// [`READ_PER_UNIT`] of them, taken before they are read, and `stop` polled with it.
struct Walk<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    seen: u32,
    /// How many times it still pays before the stop is set.
    #[cfg(test)]
    fuse: Option<u64>,
}

impl<'a> Walk<'a> {
    fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            seen: 0,
            #[cfg(test)]
            fuse: None,
        }
    }

    /// `units` more: `stop` polled, then they are charged.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn pay(&mut self, units: u64) -> Result<(), InsertError> {
        #[cfg(test)]
        match &mut self.fuse {
            Some(0) => self.stop.set(),
            Some(n) => *n -= 1,
            None => {}
        }
        self.stop.check()?;
        self.budget.charge(units)?;
        Ok(())
    }

    /// One entity more.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn step(&mut self) -> Result<(), InsertError> {
        if self.seen == 0 {
            self.pay(1)?;
        }
        self.seen = (self.seen + 1) % READ_PER_UNIT;
        Ok(())
    }

    /// `n` entities more, all paid for before the first is read.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn steps(&mut self, n: usize) -> Result<(), InsertError> {
        let per = READ_PER_UNIT as usize;
        // those the last unit still pays for
        let left = (per - self.seen as usize) % per;
        let units = n.saturating_sub(left).div_ceil(per);
        if units > 0 {
            self.pay(units as u64)?;
        }
        self.seen = ((self.seen as usize + n) % per) as u32;
        Ok(())
    }

    /// Whether `l`, a loop on `surface` whose uses are walked already, is an outer one
    /// ([`scx_brep::LoopRecord::is_outer`]). It encloses the loop afresh, so all of its [`loop_work`] is paid
    /// before it begins, `stop` polled with each unit, and a loop past [`LOOP_MOST`] is neither paid for nor
    /// read. Then each enclosure of a part is paid for, and `stop` polled, before it is made, and the read is
    /// given up where [`PARTS_MOST`] of them do not tell.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn is_outer(
        &mut self,
        l: &scx_brep::LoopRecord,
        surface: &Surface,
    ) -> Result<Outer, InsertError> {
        let Some(work) = loop_work(l) else {
            return Ok(Outer::Unread);
        };
        for _ in 0..work {
            self.pay(1)?;
        }
        let mut left = PARTS_MOST;
        // the error of a read given up is none
        let read = l.is_outer_paid(surface, |parts| {
            let Some(rest) = left.checked_sub(parts) else {
                return Err(None);
            };
            left = rest;
            self.pay(UNITS_PER_PART.saturating_mul(parts as u64))
                .map_err(Some)
        });
        match read {
            Ok(outer) => Ok(Outer::Read(outer)),
            Err(None) => Ok(Outer::Unread),
            Err(Some(e)) => Err(e),
        }
    }
}

/// The lines the edges lie on, each edge read once for all who ask.
struct Lines {
    /// How near its line an edge has to lie.
    near: f64,
    read: BTreeMap<scx_brep::EdgeId, Option<Vec3>>,
}

impl Lines {
    fn of(body: &Brep) -> Self {
        Self {
            near: 1e-3 * body.resolution().zone().mm(),
            read: BTreeMap::new(),
        }
    }

    /// The unit direction of the line `edge` lies on; `None` for any other edge. Each pole of a net's curve
    /// is an entity `walk` pays for.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn along(
        &mut self,
        body: &Brep,
        edge: scx_brep::EdgeId,
        walk: &mut Walk<'_>,
    ) -> Result<Option<Vec3>, InsertError> {
        if let Some(&known) = self.read.get(&edge) {
            return Ok(known);
        }
        let read = match body.edge(edge).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { curve, interval }) => {
                curve.line_within_paid(*interval, self.near, || walk.step())?
            }
            _ => None,
        };
        let along = read.map(|(_, dir)| dir);
        self.read.insert(edge, along);
        Ok(along)
    }
}

/// Why a feature kept in a band was not built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum KeepError {
    /// The features' faces were not deleted.
    Delete(LocalError),
    /// A cut's void was not run out past its mouth.
    Mouth(LocalError),
    /// A boss's column was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// What a boss's column puts back under it ends on the face of a round that does not roll on the
    /// boss's face (pin #22144): the column would put back what that round takes. Or a through cut's prism,
    /// from its exit to the fills it opens, reaches the fill of a round that does not roll on
    /// its support (rows PF5094, PF5607): the prism would take that fill too.
    OtherRound {
        /// That round's face, in the blend of the body without the features.
        face: FaceId,
    },
    /// What a boss's column puts back under it holds stock that the rounds which roll on the boss's face, asked
    /// alone, would leave (scx issues 4102, 4326). So another round of the call takes it, by itself or at a
    /// corner with them, but the boss's stock comes to no face of one, and which it is is not told.
    OneOfRounds {
        /// The face the boss stands on.
        support: FaceId,
        /// The edges picked in the call that do not roll on it, in the body asked, least first: candidates, of
        /// which one is enough. Where it is one edge, that is the one.
        edges: Vec<scx_brep::EdgeId>,
    },
    /// Whether what a boss's column puts back holds stock that a round which does not roll on the boss's face
    /// takes is not told: the comparison with the part rounded without those failed.
    RoundsNotTold {
        /// The face the boss stands on.
        support: FaceId,
        /// The edges picked in the call that do not roll on it, in the body asked, least first. None of them is
        /// known to be in the way.
        edges: Vec<scx_brep::EdgeId>,
        /// What failed: the rounds on the boss's face asked alone, or the Boolean with the part they leave.
        why: Box<InsertError>,
    },
    /// A cut on a curved face, or one whose rim is not made of segments, lies whole in the band of
    /// a concave asked edge (ruled 12-05): the round's fill would seal its mouth, leaving a
    /// closed cavity. Or the fill reaches the mouth of a cut with a boss across it, and the two are not kept:
    /// the boss leans and the fill lies on it, has a bore that is not opened, or something of the part is over
    /// the mouth (scx issue 2834). Or a cut carried on along its own walls meets the part before it is out of
    /// the fill (scx issue 4036).
    SealedCut {
        /// The concave asked edge whose fill covers the cut.
        edge: scx_brep::EdgeId,
        /// The cut's faces (walls and floor).
        cut: Vec<FaceId>,
    },
    /// A through cut's prism has no proved end on the fill's side (row PF5094): no round
    /// rolls on its support, a made face or its edge has no box in the support's frame, the
    /// body did not move into that frame, or the rounds stand on both sides of the support. Or a
    /// boss's foot is not placed on what is put back of it.
    Unbounded {
        /// The cut's support.
        support: FaceId,
        /// The box's or the move's failure, where one failed.
        why: Option<BodyqError>,
    },
    /// A bore crosses the corner under a concave asked edge, with a mouth in each of its faces, and
    /// its walls do not run straight from the one to the other (a cone's), or its mouth is not read along
    /// them (a wall that is a spline) and they lean to `support` (row PF8843; PF8968 is to build it).
    BoreNotCarried {
        /// The face the fill reaches the bore's mouth on.
        support: FaceId,
        /// The edge's other face, with the other mouth.
        other: FaceId,
        /// The bore's walls at `support`.
        walls: Vec<FaceId>,
    },
    /// A boss's sloping sides, carried on below its foot, do not close on the blend or on the
    /// part's own faces (row PF6778): they come together first (a cone at its apex, two planes
    /// at a line), or they could not be carried on that far.
    SidesDoNotClose {
        /// The face the boss stands on.
        support: FaceId,
        /// The boss's faces at its foot.
        sides: Vec<FaceId>,
        /// The step that failed, where one did.
        why: Option<Box<LocalError>>,
    },
    /// A boss's sides are not proved to keep above the face it stands on, or, carried on below its foot,
    /// to keep clear of each
    /// other, or the piece of the part the boss stands on is not told from the others.
    SidesNotTold {
        /// The face the boss stands on.
        support: FaceId,
        /// The boss's faces at its foot.
        sides: Vec<FaceId>,
    },
    /// Whether a cut's mouth lies in the prism of a cut in the other face of the asked edge is not
    /// told (row PF8696), so neither is whether that prism opens it.
    MouthNotTold {
        /// The cut's support.
        support: FaceId,
        /// The other cut's.
        other: FaceId,
        /// Why the plane Boolean of the two does not answer.
        why: RegionBooleanError,
    },
    /// The trace's planes, square to the picked edge, no longer cut the band one to one at the
    /// edge's tight ends: the shape goes on, the trace does not. A rim that is one edge is traced on
    /// its balls' centre ellipse there (row PF7256), so this is a rim still in several. It names no
    /// size: the one a trace reads there is a station's, not the shape's.
    Planes {
        /// The first picked edge of the rim.
        edge: scx_brep::EdgeId,
    },
    /// Another face of the same solid is not proved clear of what the band of a flat end's own rim
    /// takes (row PF8677): the cut, run on past the band's feet, could take the material there too.
    Beside {
        /// That face.
        face: FaceId,
    },
    /// The blend of a circular rim would leave a gap under a boss that overhangs it, which
    /// [`crate::WallFoot::Stop`] never does (row PF9317; PF9334 is to build it filled).
    GapUnder {
        /// The face the boss stands on.
        support: FaceId,
        /// The picked rim.
        edge: scx_brep::EdgeId,
        /// The boss's wall over the gap, where one that stands on `support` is told.
        over: Option<FaceId>,
    },
    /// The blend takes all the material a boss, a post or a peg stands on, which would leave it as a
    /// loose piece beside the part (row PF8065).
    ///
    /// Told where picks take the strip between them whole, as both edges of a cut corner can, and where
    /// a finished blend has come apart. One edge's overflow that does the same is refused before that
    /// as [`crate::RollWhy::Loose`], which names the edge and not the feature.
    SupportTaken {
        /// The face the feature stands on, where one is told.
        support: Option<FaceId>,
        /// The feature's faces.
        feature: Vec<FaceId>,
    },
    /// A peg or a rib in a cut stands out of its mouth, and a blend that takes material away reaches it
    /// there or is not told to keep clear of it (row PF12377).
    StandsInCut {
        /// The cut's support.
        support: FaceId,
        /// The blend's face, in the blend of the body without the features.
        face: FaceId,
    },
    /// The body's other solids were not set aside from the one the picks are on (row PF8677).
    Others(ErrorKind),
    /// Something of the body stands in the way of the cuts at a flat end, and a sheet, a wire or a
    /// vertex in space is in the body, which is not set aside as a solid is (row PF8677).
    Loose,
}

impl KeepError {
    /// The refusal of another blend of the same call that this one carries: whoever gives the asks, the edges or
    /// the sizes of a refusal other names does the same with it.
    pub(crate) fn carried(&mut self) -> Option<&mut InsertError> {
        match self {
            Self::RoundsNotTold { why, .. } => Some(why),
            _ => None,
        }
    }

    /// Each picked edge this names read by `to`; those that may be in the way least first and once each.
    pub(crate) fn edges_as(&mut self, to: &dyn Fn(scx_brep::EdgeId) -> scx_brep::EdgeId) {
        match self {
            Self::OneOfRounds { edges, .. } | Self::RoundsNotTold { edges, .. } => {
                for e in edges.iter_mut() {
                    *e = to(*e);
                }
                edges.sort();
                edges.dedup();
            }
            Self::SealedCut { edge, .. } | Self::Planes { edge } | Self::GapUnder { edge, .. } => {
                *edge = to(*edge);
            }
            Self::Delete(..)
            | Self::Mouth(..)
            | Self::Make(..)
            | Self::Boolean(..)
            | Self::OtherRound { .. }
            | Self::Unbounded { .. }
            | Self::BoreNotCarried { .. }
            | Self::SidesDoNotClose { .. }
            | Self::SidesNotTold { .. }
            | Self::MouthNotTold { .. }
            | Self::Beside { .. }
            | Self::SupportTaken { .. }
            | Self::StandsInCut { .. }
            | Self::Others(..)
            | Self::Loose => {}
        }
    }

    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Delete(e) | Self::Mouth(e) => e.kind(),
            Self::SidesDoNotClose { why: Some(e), .. } => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::RoundsNotTold { why, .. } => why.kind(),
            Self::MouthNotTold { why, .. } => why.kind(),
            Self::OtherRound { .. }
            | Self::OneOfRounds { .. }
            | Self::BoreNotCarried { .. }
            | Self::SidesNotTold { .. }
            | Self::Planes { .. }
            | Self::Beside { .. }
            | Self::GapUnder { .. }
            | Self::SupportTaken { .. }
            | Self::StandsInCut { .. }
            | Self::Loose => ErrorKind::Unsupported,
            Self::Others(kind) => *kind,
            Self::SealedCut { .. } | Self::SidesDoNotClose { why: None, .. } => ErrorKind::Refused,
            Self::Unbounded { why: Some(e), .. } => e.kind(),
            Self::Unbounded { why: None, .. } => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for KeepError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Delete(e) => write!(f, "the features' faces are not deleted: {e}"),
            Self::Mouth(e) => write!(f, "a cut's void is not run out past its mouth: {e}"),
            Self::Make(e) => write!(f, "a boss's column is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::OtherRound { .. } => write!(
                f,
                "a boss's column or a through cut's prism reaches a round that does not roll on \
                 its face"
            ),
            Self::OneOfRounds { edges, .. } => write!(
                f,
                "what goes back under a boss is taken by another round of the same call, one that does \
                 not roll on the boss's face: {} picked edges may be the one",
                edges.len()
            ),
            Self::RoundsNotTold { why, .. } => write!(
                f,
                "whether another round of the same call takes what goes back under a boss is not \
                 told: {why}"
            ),
            Self::SealedCut { cut, .. } => write!(
                f,
                "a cut of {} faces lies under the fill of a concave round, which would seal it: \
                 make the round before the cut",
                cut.len()
            ),
            Self::BoreNotCarried { .. } => write!(
                f,
                "a bore across the corner does not run straight from its mouth in one face of the \
                 edge to its mouth in the other"
            ),
            Self::MouthNotTold { why, .. } => write!(
                f,
                "whether a cut's mouth opens into another cut's is not told: {why}"
            ),
            Self::Planes { .. } => write!(
                f,
                "the band is traced on planes square to the edge, which do not cut it one to one \
                 at the edge's tight ends"
            ),
            Self::Beside { .. } => write!(
                f,
                "another face of the solid stands in or beside what the band of the flat's own rim \
                 takes"
            ),
            Self::GapUnder { .. } => write!(
                f,
                "a boss hangs over the blend of the rim, which would leave a gap under it"
            ),
            Self::SupportTaken { .. } => write!(
                f,
                "the blend takes away all the material that a boss or a post stands on, which would \
                 leave it loose; use a smaller size, or add it after the blend"
            ),
            Self::StandsInCut { .. } => write!(
                f,
                "a peg or a rib in a hole stands out of its mouth, where a blend that takes material \
                 away reaches it"
            ),
            Self::Loose => write!(
                f,
                "something stands in the way of the cuts at the flat end, and the body has a sheet, \
                 a wire or a loose vertex, which is not set aside for them"
            ),
            Self::Others(_) => write!(
                f,
                "the body's other solids are not set aside from the picked one"
            ),
            Self::Unbounded { why: Some(e), .. } => {
                write!(f, "what a kept feature reaches is not read: {e}")
            }
            Self::Unbounded { why: None, .. } => {
                write!(f, "a cut's prism has no proved end over its support")
            }
            Self::SidesDoNotClose { why: Some(e), .. } => {
                write!(
                    f,
                    "a boss's sloping sides are not carried on below its foot: {e}"
                )
            }
            Self::SidesNotTold { .. } => write!(
                f,
                "a boss's sides are not proved to keep above the \
                 face it stands on, to stay clear of each other, or to hold one piece of the part"
            ),
            Self::SidesDoNotClose { why: None, .. } => write!(
                f,
                "a boss's sloping sides, carried on below its foot, meet each other before they \
                 reach the blend"
            ),
        }
    }
}

/// A feature kept in a band.
struct Feature {
    /// The face its footprint is a loop of.
    support: FaceId,
    /// Its faces: walls, caps, a cut's floor.
    faces: Vec<FaceId>,
    /// A boss's column (`None` for a cut).
    column: Option<Column>,
    /// A cut in a concave round's band: its walls continued through the fill.
    through: Option<Through>,
    /// The cuts in a boss's own faces, for a boss in a concave round's band ([`bores`]): none of
    /// their faces is in `faces`.
    bores: Vec<Feature>,
    /// The edges of a boss's other holes, in its sides or in an end that is not flat, their mouths' and all
    /// others of their faces, each with a face of the hole ([`other_mouths`]): nothing opens these through a
    /// fill.
    mouths: Vec<(scx_brep::EdgeId, FaceId)>,
    /// Whether it is a cut that runs on through the body to other mouths.
    open: bool,
    /// The mouth of a cut with a boss across it, in a concave round's band ([`beside`]).
    beside: Option<Mouth>,
    /// Whether a wall of the boss across that mouth leans.
    leans: bool,
}

/// Whether a concave round's fill goes over what the boss across a cut's mouth leaves open of it
/// ([`beside`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mouth {
    /// It is told to keep off it.
    Clear,
    /// It does, or that is not told, that of the round of this edge. The insert, with the two on the body,
    /// would close the cut there or count part of the fill twice, with no word of either.
    Under(scx_brep::EdgeId),
}

/// A cut in a concave round's band: one that runs on through the body (a hole whose faces, from
/// its walls, reach the support again; PF2614) or a blind one, however its walls lean (PF7800).
/// It goes on through the round's fill along its own walls where they run along one line ([`own_run`]), else
/// straight up from its mouth. The kept set is `R0 \ (C \ B)`,
/// `C` the footprint's prism through the cut's exit and past the fills of the rounds rolling
/// on the support (no further, rows `PF5094`, `PF5607`): the round less its fill over the cut, the
/// pin's sheet sectioned by the cut's walls (`keep_features_in_bands` takes every inner loop
/// of a cut, its walls alone).
struct Through {
    /// The footprint's frame: origin on the support, z along its normal.
    frame: Frame,
    /// The footprint in that frame.
    segs: Vec<Segment>,
    /// Whether it ends in the body.
    blind: bool,
    /// Whether it may go out of its footprint's column, by more than the zone ([`cut_inside`]).
    undercut: bool,
    /// The other mouth of the bore this is, in the asked edge's other face (row PF8843).
    crossing: Option<Crossing>,
    /// How it goes on through the fill.
    goes: Goes,
    /// The middle of its mouth's box on the support; `None` where the support is no plane.
    middle: Option<Point3>,
    /// The reach taken for it from its mouth to the far end of the fill ([`FillAhead::length`]): an estimate, no bound
    /// for every run.
    far: f64,
    /// How far its prism goes behind the middle of its mouth, at most, where the cut is opened as it is there; `None`
    /// where the prism goes past the cut's end.
    behind: Option<f64>,
    /// Whether the middle of its mouth lies in the prism of a cut in the edge's other face that runs another way: it
    /// comes out in that one, and ends there ([`open_into_others`]).
    ends_in_other: bool,
    /// The cosine of the prism's lean from the support's normal.
    square: f64,
    /// Whether the frame's z goes the way of the support's own normal; `None` where the support is no plane.
    along: Option<bool>,
    /// The face the rounds over it roll on: its support, or the one its boss stands on.
    base: FaceId,
    /// The cut, by its place in [`Kept`], whose prism opens this one too, so it has none of its own: a
    /// bore's other mouth ([`pair_mouths`]), which that prism runs on through, or a mouth that
    /// lies whole in it ([`open_into_others`], row PF8696).
    opened: Option<usize>,
}

/// How a cut's prism goes on through a concave round's fill.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Goes {
    /// Straight up from the support, or as a bore across the corner.
    Up,
    /// Leaning from the support's normal along its own walls alone ([`own_run`]): it may meet the part before it is
    /// out of the fill.
    Slanting,
}

/// A straight bore with a mouth in each face of a concave asked edge (row PF8843).
#[derive(Clone, Copy)]
struct Crossing {
    /// The way it runs, out of the support.
    run: Vec3,
    /// The first rim edge of its mouth on the support.
    mouth: scx_brep::EdgeId,
    /// The first rim edge of the other.
    other: scx_brep::EdgeId,
    /// The edge's other face, or the one that mouth is in.
    face: FaceId,
    /// Whether the other mouth is told. Where it is not (a countersink's rim), `other` is `mouth` itself and only a wider
    /// prism along `run` opens the bore ([`open_into_others`]); it is refused where there is none (row PF8899).
    told: bool,
}

/// A boss's column: what of the body stands in it is put back on the round.
struct Column {
    /// The footprint's frame: origin on the support, z away from the material, towards the
    /// boss.
    frame: Frame,
    /// The footprint in that frame.
    segs: Vec<Segment>,
    /// The footprint's box.
    footbox: Extent3d,
    /// The boss's faces at its foot.
    walls: Vec<FaceId>,
    /// For a boss leaving its footprint's column (widening, leaning or overhanging, wholly on
    /// the boss's side of the support's plane): the rectangle `[x0, y0, x1, y1]` in the frame
    /// that holds the boss's faces' boxes, grown by its own size each way. Above the support
    /// the column is that rectangle's prism, below it the footprint's, the pin's walls
    /// continued down from the footprint under a boss kept whole.
    over: Option<[f64; 4]>,
    /// For a boss with a side at its foot that leans to the support's normal, under a convex
    /// blend stopped on the walls: what carries its sides on (row PF6778).
    slopes: Option<Slopes>,
    /// Under a concave blend, the boss as it is put back where it stands ([`alone`], row `PF10803`): it needs
    /// no column.
    alone: Option<Alone>,
    /// Whether it was read under a blend that adds material ([`one_of_two`]).
    adds: bool,
}

/// A boss's sides at its foot, to be carried on below it along their own surfaces.
struct Slopes {
    /// The faces at the foot.
    walls: Vec<FaceId>,
    /// The foot's edges.
    rim: Vec<scx_brep::EdgeId>,
    /// The depth below the foot at which the sides come together, where that is read: a cone's
    /// apex, a sphere's lowest point, the end of a foot edge between two straight ones.
    meet: Option<f64>,
    /// Whether a side is not read upright: `false` where only the foot's outline is not read (a net's).
    aslant: bool,
}

/// What [`ahead`] reads.
pub(crate) struct Ahead {
    /// The features to take off for the blend and put back.
    pub(crate) kept: Option<Kept>,
    pub(crate) standing: Standing,
}

/// The holes that nothing opens in what stays on the body, on more feet than one ([`on_feet`]). A blend with a
/// feature to take off is one of the body without it, which is read afresh: the holes left there are watched
/// by that blend. Else [`Standing::open`] asks after them.
#[derive(Default)]
pub(crate) struct Standing {
    /// Each edge of theirs with a face of the hole ([`other_mouths`]), by the face it all stands on.
    mouths: BTreeMap<FaceId, BTreeSet<(scx_brep::EdgeId, FaceId)>>,
    /// The concave asked edges.
    adding: BTreeSet<scx_brep::EdgeId>,
}

impl Standing {
    /// Refuses the blend `at` of `body` by `changes` where its fill stands in one of the holes, `since` being
    /// the work charged before it.
    ///
    /// # Errors
    ///
    /// Those of [`mouths_open`].
    pub(crate) fn open(
        &self,
        body: &Brep,
        (at, changes): (&Brep, &Changes),
        since: u64,
        cx: &mut Cx<'_>,
    ) -> Result<(), InsertError> {
        if self.mouths.is_empty() {
            return Ok(());
        }
        reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let mut holes = Vec::new();
            for (&support, mouths) in &self.mouths {
                for &(e, hole) in mouths {
                    walk.step()?;
                    holes.push((support, e, hole));
                }
            }
            let to = (at, changes, Back::Stayed);
            mouths_open(body, to, (&holes, &self.adding), &mut walk)
        })
    }
}

/// How what a hole is in came to be on the blended body.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Back {
    /// Taken off and put back, its entities named as [`TAKEN_OFF`].
    Put,
    /// It stayed: an entity the blend left alone keeps its id and is in no list of the changes.
    Stayed,
}

/// The features `asks` keep on `body` (module docs), decided before the blend.
pub(crate) struct Kept {
    features: Vec<Feature>,
    /// The rims whose ball stands still on the bar's axis inside the foot of a boss that goes round
    /// the axis, with one of the boss's faces: that foot is a far edge the round rolls past
    /// ([`goes_round`], row `PF9074`), unless it ends there ([`Self::at_feet`]).
    past: Vec<(scx_brep::EdgeId, FaceId)>,
    /// The concave asked edges that end on each boss's support: their fills stand on it too
    /// ([`at_end`]).
    ending: BTreeMap<FaceId, BTreeSet<scx_brep::EdgeId>>,
    /// The concave asked edges, whose blends only add material, where a boss, or what stands out of a
    /// cut, is put back as it is.
    adding: BTreeSet<scx_brep::EdgeId>,
    /// Whether the features are what [`Self::at_feet`] left.
    feet: bool,
}

impl Kept {
    /// The features left where the round ends at the feet it passes else (row `PF9277`): such a boss
    /// stays on the body, as under a narrower round. `None` where that is all of them.
    pub(crate) fn at_feet(mut self) -> Option<Self> {
        self.feet = true;
        let feet: Vec<FaceId> = self.past.drain(..).map(|(_, f)| f).collect();
        let stays = |k: &Feature| !k.faces.iter().any(|f| feet.contains(f));
        // and its bores with it, whose mouths are in its own faces
        let off: BTreeSet<FaceId> = (self.features.iter().filter(|k| !stays(k)))
            .flat_map(|k| k.faces.iter().copied())
            .collect();
        (self.features).retain(|k| stays(k) && !off.contains(&k.support));
        (!self.features.is_empty()).then_some(self)
    }
}

/// [`Kept`] for `asks` on `body` and what is [`Standing`] there, no [`Kept`] where no feature lies whole in
/// a band of an asked edge this module reads (module docs). Only an asked edge with a candidate loop on a face
/// reads its contact. Owes [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where a
/// contact read took a refusal as none ([`crate::trace::contact`], RD11), whatever the answer. All it reads is
/// charged to `budget`, whatever the answer.
///
/// # Errors
///
/// A spent budget and a stop, from reading a contact or an edge.
#[expect(
    clippy::too_many_lines,
    reason = "one pass over the asked edges that gathers the features in their bands"
)]
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    wall_foot: crate::WallFoot,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Retried<Ahead>, InsertError> {
    let mut retried = None;
    let asked: BTreeSet<_> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let zone = body.resolution().zone().mm();
    let mut features: Vec<Feature> = Vec::new();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    // the edge whose band each feature was found in
    let mut of_edge: Vec<scx_brep::EdgeId> = Vec::new();
    let mut past: Vec<(scx_brep::EdgeId, FaceId)> = Vec::new();
    let mut lines = Lines::of(body);
    let mut unread: Vec<Unread> = Vec::new();
    let mut standing = Standing::default();
    for ask in asks {
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else { continue };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let fins: Vec<_> = e.fins().collect();
            let &[fa, fb] = fins.as_slice() else { continue };
            if fa.face == fb.face {
                continue;
            }
            // the cheap test first: a loop on a face of the edge that holds no asked edge
            let candidates = |f: FaceId| {
                body.face(f).is_some_and(|face| {
                    face.loops()
                        .any(|l| l.uses().all(|u| !asked.contains(&u.edge().id())))
                })
            };
            if !candidates(fa.face) && !candidates(fb.face) {
                continue;
            }
            // a net proved to be a plane or a cylinder is read as that (row PF8157), unless
            // promotion is off
            let mut read_as = |f: FaceId| {
                if !cx.settings.promotes() {
                    return Ok(body.face(f).map(|f| f.surface().clone()));
                }
                crate::flat::read_as(body, f, 1e-3 * zone, budget, cx.stop)
                    .map_err(|h| InsertError::Plan(h.into()))
            };
            let (Some(mut sa), Some(mut sb)) = (read_as(fa.face)?, read_as(fb.face)?) else {
                continue;
            };
            let line = lines.along(body, edge, &mut Walk::new(budget, cx.stop))?;
            let mut along = Along::of(zone, (e.ends(), line), curve, *interval, [&sa, &sb]);
            // with promotion off two nets proved planes are read as those for one thing: whether a concave
            // blend between them runs into a boss, which is then put back as it is ([`Column::alone`], row
            // PF10851)
            let nets = along.is_none() && !cx.settings.promotes();
            if nets {
                let (Some(a), Some(b)) = (
                    at_end::plane_of(body, fa.face, budget, cx)?,
                    at_end::plane_of(body, fb.face, budget, cx)?,
                ) else {
                    continue;
                };
                (sa, sb) = (a, b);
                along = Along::of(zone, (e.ends(), line), curve, *interval, [&sa, &sb]);
            }
            let Some(along) = along else {
                continue;
            };
            let size = ask.size.scale().mm();
            // a concave round only adds material: a boss in its band stands through it, and a
            // cut under it is refused as sealed (module docs)
            let Character::Sharp(bend) = crate::plan::character(body, edge, size, budget, cx.stop)
                .map_err(InsertError::Plan)?
            else {
                continue;
            };
            if nets && bend == Bend::Convex {
                continue;
            }
            // Only a cut wholly under a convex arc of constant size. A contact crossing
            // the mouth belongs to the trim, even close to the far side of the mouth.
            if matches!(along, Along::Arc { .. })
                && (bend != Bend::Convex || matches!(ask.size, Size::Law(_)))
            {
                continue;
            }
            // a concave edge reads its contact only with a loop on a face of the edge whose
            // first rim edge is sharp (a boss's or a cut's)
            if bend == Bend::Concave {
                let mut sharp_loop = false;
                for f in [fa.face, fb.face] {
                    let Some(face) = body.face(f) else { continue };
                    for l in face.loops() {
                        if sharp_loop || l.uses().any(|u| asked.contains(&u.edge().id())) {
                            continue;
                        }
                        let Some(first) = l.uses().next() else {
                            continue;
                        };
                        sharp_loop = matches!(
                            crate::plan::character(body, first.edge().id(), size, budget, cx.stop,)
                                .map_err(InsertError::Plan)?,
                            Character::Sharp(_)
                        );
                    }
                }
                if !sharp_loop {
                    continue;
                }
            }
            // a round of one size has one section all along, so its contact is read where no
            // loop of either face seems to reach ([`clear_station`]): a foot in a hole or on its rim is no foot (row
            // `PF7469`: a hole touching the contact line beside the edge's middle). A law's is
            // read at the middle, whose value `LawWidth` measures from
            let station = match ask.size {
                Size::Law(_) => None,
                _ => clear_station(body, [fa.face, fb.face], &asked, along, curve, *interval),
            };
            let mut read = Retried {
                value: None,
                retried: None,
            };
            let owed = crate::trace::contacts_at(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                &[station],
                budget,
                cx.stop,
                |at| {
                    match at {
                        crate::trace::At::Contact(c) => read.value = Some(*c),
                        crate::trace::At::None => {}
                        crate::trace::At::Unsolved => {
                            read.retried = Some(scx_num::cert::Owed::PinRetry);
                        }
                    }
                    false
                },
            )
            .map(|owed| retried = retried.or(owed));
            let read = owed.map(|()| read);
            let contact = match read {
                Ok(read) => {
                    retried = retried.or(read.retried);
                    read.value
                }
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            };
            // no station: a ball as wide as the bar it goes round (row PF9074)
            let feet = match &contact {
                Some(c) => c
                    .station
                    .feet()
                    .first()
                    .copied()
                    .zip(c.station.feet().get(1).copied())
                    .map(|(p, q)| (c.faces, [p, q])),
                None if bend == Bend::Convex => still_feet(
                    body,
                    edge,
                    along,
                    [(fa.face, &sa), (fb.face, &sb)],
                    &ask.size,
                    curve.point(interval.min()),
                    cx.doc.resolution().approx().mm(),
                )
                .map(|feet| ([fa.face, fb.face], feet)),
                // the trace has no station where a rail rests on an edge of its face, as on the straight
                // side of a slot that far from the edge: the loop is in the band all the same
                None if !matches!(ask.size, Size::Law(_)) => {
                    // the regions the feet are looked up in
                    if matches!(along, Along::Line(_)) {
                        for face in [fa.face, fb.face].into_iter().filter_map(|f| body.face(f)) {
                            crate::by_radius::region(face, budget, cx.stop)?;
                        }
                    }
                    flat_feet(
                        body,
                        edge,
                        along,
                        [(fa.face, &sa), (fb.face, &sb)],
                        (&ask.size, ask.section),
                        curve.point(station.unwrap_or_else(|| interval.mid())),
                    )
                    .map(|feet| ([fa.face, fb.face], feet))
                }
                None => None,
            };
            let Some((faces, feet)) = feet else {
                continue;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            // a law's band narrows and widens with it. On a plane along a straight
            // `Curve::Line` edge (whose parameter runs with the length along it) its greatest
            // width over the footprint is read from the law's certified range and the wedge
            // (`LawWidth`); any other law's band is read per footprint, as the band of the
            // law's greatest value over the footprint's span (`widest`)
            let law = match &ask.size {
                Size::Law(l) => Some(l),
                _ => None,
            };
            let strip = match (law, along, &contact) {
                (Some(l), Along::Line(dir), Some(contact)) => {
                    LawWidth::of(l, edge, e.ends(), curve, *interval, dir, contact, a)
                }
                _ => None,
            };
            for (support, foot) in faces.into_iter().zip(feet) {
                let foot_at = foot;
                let Some(face) = body.face(support) else {
                    continue;
                };
                let surface = if support == fa.face { &sa } else { &sb };
                let normal = match surface {
                    Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
                    _ => None,
                };
                // the band on a plane, or on a curved support the round runs along (module
                // docs); none on any other support. A law's is read per footprint below,
                // unless it is a strip `LawWidth` reads.
                let band = match (along, normal, strip.clone()) {
                    (Along::Line(dir), Some(_), Some(w)) => {
                        Some(Band::strip(a, b, dir, foot, Across::Law(w)))
                    }
                    _ if law.is_some() => {
                        if band_of(along, normal.is_some(), surface, (a, b), foot, zone, true)
                            .is_none()
                        {
                            continue;
                        }
                        None
                    }
                    _ => {
                        let Some(band) =
                            band_of(along, normal.is_some(), surface, (a, b), foot, zone, false)
                        else {
                            continue;
                        };
                        Some(band)
                    }
                };
                for (at, l) in face.loops().enumerate() {
                    cx.stop.check()?;
                    if l.uses().any(|u| asked.contains(&u.edge().id())) {
                        continue;
                    }
                    budget.charge(1)?;
                    // a law's band over this footprint: the band of a constant round of the
                    // law's greatest value over the footprint's span, read on its near side
                    let widened;
                    let band = match (&band, law) {
                        (Some(band), _) => band,
                        (None, Some(edge_law)) => {
                            let Some(size) = loop_box(l).and_then(|footbox| {
                                widest(edge_law, edge, e.ends(), curve, *interval, a, footbox)
                            }) else {
                                continue;
                            };
                            let read = crate::trace::contact(
                                body,
                                edge,
                                &size,
                                ask.section,
                                cx.doc.resolution().approx(),
                                budget,
                                cx.stop,
                            );
                            let wide = match read {
                                Ok(read) => {
                                    retried = retried.or(read.retried);
                                    let Some(c) = read.value else {
                                        continue;
                                    };
                                    c
                                }
                                Err(TraceError::Exhausted(x)) => {
                                    return Err(InsertError::Exhausted(x));
                                }
                                Err(_) => return Err(InsertError::Stopped),
                            };
                            let feet = wide.station.feet();
                            let Some(&foot) = wide
                                .faces
                                .iter()
                                .position(|&f| f == support)
                                .and_then(|i| feet.get(i))
                            else {
                                continue;
                            };
                            let Some(b) =
                                band_of(along, normal.is_some(), surface, (a, b), foot, zone, true)
                            else {
                                continue;
                            };
                            widened = b;
                            &widened
                        }
                        (None, None) => continue,
                    };
                    let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
                    let concave = bend == Bend::Concave;
                    // a constant round's strip also reads a footprint astride its contact line,
                    // its near side inside: a convex round keeps a boss as a law's band does
                    // (whole on its footprint's column: row PF5551, the pin's figure); a concave one only as a through
                    // cut (PF2660). Under [`crate::WallFoot::Stop`] every convex blend keeps it
                    // the same way, chamfers of every kind too (row PF5612, Brett D69: one
                    // behaviour for every blend kind); under [`crate::WallFoot::CutUnder`] a
                    // convex blend takes it (the chamfer's ruling d7, as the pin's chamfer),
                    // cutting under the boss's foot
                    let stops = wall_foot == crate::WallFoot::Stop;
                    let astride_band = match (along, normal) {
                        (Along::Line(dir), Some(_)) if law.is_none() && (concave || stops) => {
                            Some(Band::strip(a, b, dir, foot, Across::Near(false)))
                        }
                        // across a rim's contact circle too, wherever on it the boss stands (row
                        // PF9334: trimmed by the insert, the round was cut away under the boss at
                        // some angles)
                        (Along::Ring { centre, axis }, Some(_))
                            if law.is_none() && !concave && stops =>
                        {
                            Some(Band::ring(centre, axis, a, foot, true))
                        }
                        _ => None,
                    };
                    let whole = in_band(l, band, zone, budget, cx)?;
                    // a constant round's band also takes a footprint that comes to its contact
                    // line, for a cut (row PF7372, module docs)
                    // perf: PF7372: one more reading of a footprint that is not whole in the
                    // band of a convex constant round
                    let touch_band = match law {
                        None if !whole && !concave && !matches!(along, Along::Arc { .. }) => {
                            band.reaching(foot, zone)
                        }
                        _ => None,
                    };
                    let touches = match &touch_band {
                        Some(near) => in_band(l, near, zone, budget, cx)?,
                        None => false,
                    };
                    // (on a net it is the wall's foot route's, which puts the faces on their
                    // planes: row PF7037; across a rim's contact circle, the insert's)
                    let stored = nets || matches!(face.surface(), Surface::Plane(_));
                    let astride = !whole
                        && !touches
                        && stored
                        && match &astride_band {
                            Some(wide) => in_band(l, wide, zone, budget, cx)?,
                            None => false,
                        };
                    // a cut with a boss across its mouth that the fill may reach, and that runs on past an end
                    // of the edge: the insert has no word for it either
                    let past_end = concave
                        && normal.is_some()
                        && !(whole || touches || astride)
                        && reached(body, l, (band, size, zone), budget, cx)?;
                    let Some(footbox) =
                        loop_box(l).filter(|_| whole || touches || astride || past_end)
                    else {
                        continue;
                    };
                    // a footprint is an inner loop: the face's outline round a hole whose rim is
                    // asked is none, however far past it the blend goes (row PF9278)
                    let record = (face.record().loops.get(at)).filter(|_| normal.is_some());
                    let outer = match record {
                        Some(x) => {
                            let mut walk = Walk::new(budget, cx.stop);
                            walk.steps(x.uses.len())?;
                            walk.is_outer(x, face.surface())?.told()
                        }
                        None => None,
                    };
                    if outer == Some(true) {
                        continue;
                    }
                    // a loop round a rim's axis holds the blend's whole contact circle, and the
                    // flat the blend would leave with it (row PF9205). A concave rim's ball rests
                    // on that loop, which shapes the round and is no feature of it. Under a ball
                    // as wide as the bar the band is the whole flat (row PF9074): nothing is left
                    // there for a loop to hold
                    let point = matches!(band, Band::Ring { radii, .. } if !radii[0].is_finite());
                    let about = match along {
                        Along::Ring { centre, .. } if normal.is_some() && !point => {
                            goes_round(&face, at, centre, zone, budget, cx)?
                        }
                        _ => false,
                    };
                    if about && concave {
                        continue;
                    }
                    let planar = match normal {
                        Some(normal) => {
                            let (at, x_dir) = band.frame_at();
                            let Some(frame) = Frame::new(at, normal, x_dir) else {
                                continue;
                            };
                            Some((normal, frame, footprint(l, &frame, normal, zone)))
                        }
                        None => None,
                    };
                    let planar_support = planar.is_some();
                    let foot = (planar, footbox);
                    // a boss a convex round is to stop on, for [`Unread`]
                    let to_stop = stops && !concave && matches!(along, Along::Line(_));
                    let again = foot.0.clone().filter(|_| to_stop);
                    let read = feature(
                        body,
                        support,
                        (at, &rim, outer == Some(false)),
                        Some((edge, band, asks)),
                        &asked,
                        foot,
                        (size, concave, stops && !concave, false),
                        budget,
                        cx,
                    );
                    let mut feature = match read {
                        Ok(Some(feature)) if !nets || feature.column.is_some() => feature,
                        Ok(_) => {
                            if concave && planar_support && outer == Some(false) {
                                let (bores, mouths) =
                                    on_feet(body, support, &rim, (size, &asked), budget, cx)?;
                                if !mouths.is_empty() {
                                    let mut walk = Walk::new(budget, cx.stop);
                                    let of = standing.mouths.entry(support).or_default();
                                    for m in mouths {
                                        walk.step()?;
                                        of.insert(m);
                                    }
                                }
                                for b in bores {
                                    if !b.faces.iter().any(|f| taken.contains(f)) {
                                        taken.extend(b.faces.iter().copied());
                                        of_edge.push(edge);
                                        features.push(b);
                                    }
                                }
                            }
                            unread.extend(again.map(|planar| Unread {
                                support,
                                at,
                                rim,
                                foot: (planar, footbox),
                                size,
                            }));
                            continue;
                        }
                        Err(InsertError::Kept { ref cause, .. })
                            if nets && !crate::carry_on::stops(cause.kind()) =>
                        {
                            continue;
                        }
                        // across a rim's contact circle a boss not told to stand on its own side of
                        // the flat is the insert's, as one that leans is
                        Err(InsertError::Kept {
                            cause: KeepError::SidesNotTold { .. },
                            ..
                        }) if (astride || touches) && matches!(along, Along::Ring { .. }) => {
                            continue;
                        }
                        Err(e) => return Err(e),
                    };
                    // so a blind hole alone is kept there. A boss stops the blend at its foot, or
                    // lets it roll past, as [`crate::EdgeOverflow`] says (Brett D134 to D136), and
                    // the insert carries the blend over a through bore's walls: neither is a
                    // feature of the band. A boss that holds the axis and crosses the contact circle
                    // has no such foot: the round ends on the flat beside it (row PF9334)
                    if about && !astride && (feature.column.is_some() || feature.open) {
                        continue;
                    }
                    // astride a convex round a cut takes the blend as it is (the same body
                    // either way), and so does what neither a column nor a prism keeps
                    let kept = feature.column.is_some()
                        || (concave && (feature.through.is_some() || feature.beside.is_some()));
                    // a boss that leans, across a rim's contact circle, is no column of its foot: the
                    // round's rail runs into it, which the insert reads (row PF1375)
                    let leans = matches!(along, Along::Ring { .. })
                        && (feature.column.as_ref()).is_some_and(|c| {
                            c.over.is_some() || c.slopes.as_ref().is_some_and(|s| s.aslant)
                        });
                    // and beside a net, the bar's wall or the boss's own, the boss is the insert's: that
                    // the column's Boolean meets it is not known before it is tried
                    let nets = || {
                        let beside = body.edge(edge).into_iter().flat_map(scx_brep::Edge::fins);
                        (beside.map(|x| x.face))
                            .chain(feature.faces.iter().copied())
                            .filter_map(|f| body.face(f))
                            .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
                    };
                    // one that touches the contact circle answers to the same (1313C)
                    let across = astride || (touches && feature.column.is_some());
                    if across && matches!(along, Along::Ring { .. }) && (!stored || leans || nets())
                    {
                        continue;
                    }
                    if (astride || past_end) && !kept {
                        continue;
                    }
                    // a boss at the contact line is read as one astride it: under
                    // [`crate::WallFoot::Stop`] by a straight round alone, else as it is
                    if touches && feature.column.is_some() && astride_band.is_none() {
                        continue;
                    }
                    if concave
                        && feature.column.is_none()
                        && feature.through.is_none()
                        && feature.beside.is_none()
                    {
                        return Err(InsertError::Kept {
                            face: support,
                            cause: KeepError::SealedCut {
                                edge,
                                cut: feature.faces,
                            },
                        });
                    }
                    // a cut whose mouth lies in the band of a convex and of a concave round
                    // goes up through the fill, whichever was asked first: its prism opens the
                    // round that takes away too, its void not the fill (row PF8643)
                    if feature.through.is_some() {
                        let stays = |k: &Feature| {
                            k.column.is_some()
                                || k.through.is_some()
                                || !k.faces.iter().any(|f| feature.faces.contains(f))
                        };
                        (features, of_edge) = features
                            .into_iter()
                            .zip(of_edge)
                            .filter(|(k, _)| stays(k))
                            .unzip();
                        for f in &feature.faces {
                            taken.remove(f);
                        }
                        for k in &features {
                            taken.extend(k.faces.iter().copied());
                        }
                    }
                    let mut bores = std::mem::take(&mut feature.bores);
                    let mut walk = Walk::new(budget, cx.stop);
                    if let Some(of) = one_of_two(&mut features, &mut feature, &bores, &mut walk)? {
                        of_edge.extend(bores.iter().map(|_| edge));
                        features.append(&mut bores);
                        if contact.is_none()
                            && !concave
                            && goes_round(&face, at, foot_at, zone, budget, cx)?
                        {
                            past.push((edge, of));
                        }
                        continue;
                    }
                    let all = || core::iter::once(&feature).chain(&bores);
                    if all().any(|f| f.faces.iter().any(|f| taken.contains(f))) {
                        // a cut with a boss across its mouth in the bands of two rounds: open through
                        // the fill where either goes over the mouth
                        if let Some(under @ Mouth::Under(_)) = feature.beside {
                            let mut walk = Walk::new(budget, cx.stop);
                            for k in &mut features {
                                walk.step()?;
                                if k.support == support && k.beside == Some(Mouth::Clear) {
                                    walk.steps(k.faces.len())?;
                                    if k.faces == feature.faces {
                                        k.beside = Some(under);
                                    }
                                }
                            }
                        }
                        // not kept, so nothing would open it: refused as it is
                        all().try_for_each(carried_or_refused)?;
                        continue;
                    }
                    taken.extend(all().flat_map(|f| f.faces.iter().copied()));
                    of_edge.extend(all().map(|_| edge));
                    if contact.is_none()
                        && !concave
                        && feature.column.is_some()
                        && goes_round(&face, at, foot_at, zone, budget, cx)?
                    {
                        past.extend(feature.faces.first().map(|&f| (edge, f)));
                    }
                    features.push(feature);
                    features.extend(bores);
                }
            }
        }
    }
    // a boss on a face a concave edge ends on, which its fill runs into (row PF10803)
    let at_ends = at_end::standing(body, asks, &asked, &mut lines, budget, cx)?;
    retried = retried.or(at_ends.retried);
    for (edge, mut feature) in at_ends.value {
        let mut bores = std::mem::take(&mut feature.bores);
        let mut walk = Walk::new(budget, cx.stop);
        if one_of_two(&mut features, &mut feature, &bores, &mut walk)?.is_some() {
            of_edge.extend(bores.iter().map(|_| edge));
            features.append(&mut bores);
            continue;
        }
        let all = || core::iter::once(&feature).chain(&bores);
        // in the band of an edge beside its support too, and kept as that
        if all().any(|f| f.faces.iter().any(|f| taken.contains(f))) {
            continue;
        }
        taken.extend(all().flat_map(|f| f.faces.iter().copied()));
        of_edge.extend(all().map(|_| edge));
        features.push(feature);
        features.extend(bores);
    }
    for one in unread {
        one.read(body, &mut features, &asked, budget, cx)?;
    }
    // a hole in an earlier round that a blend rolls onto (row PF11545)
    for (edge, feature) in
        rolled::holes(body, asks, &asked, &taken, &mut Walk::new(budget, cx.stop))?
    {
        taken.extend(feature.faces.iter().copied());
        of_edge.push(edge);
        features.push(feature);
    }
    let supports = features.iter().filter(|f| f.column.is_some());
    let supports = supports.map(|f| f.support).collect();
    let ending = at_end::ending_on(body, asks, &supports, &mut lines, budget, cx)?;
    let mut adding = BTreeSet::new();
    let alone = |f: &Feature| f.column.as_ref().is_some_and(|c| c.alone.is_some());
    if !standing.mouths.is_empty()
        || features
            .iter()
            .any(|f| f.through.is_some() || f.beside.is_some() || !f.mouths.is_empty() || alone(f))
    {
        for ask in asks {
            let size = ask.size.scale().mm();
            for &e in &ask.edges {
                let bend = crate::plan::character(body, e, size, budget, cx.stop)
                    .map_err(InsertError::Plan)?;
                if matches!(bend, Character::Sharp(Bend::Concave)) {
                    adding.insert(e);
                }
            }
        }
    }
    pair_mouths(&mut features);
    open_into_others(&mut features, &of_edge, body.resolution(), budget, cx)?;
    features.iter().try_for_each(carried_or_refused)?;
    standing.adding.clone_from(&adding);
    Ok(Retried {
        value: Ahead {
            kept: (!features.is_empty()).then_some(Kept {
                features,
                past,
                ending,
                adding,
                feet: false,
            }),
            standing,
        },
        retried,
    })
}

/// A loop in the band of a convex blend that is read as no feature: a boss may be one because a bore of its
/// own runs on under its support.
struct Unread {
    support: FaceId,
    /// Its place among the support's loops, and its edges.
    at: usize,
    rim: Vec<scx_brep::EdgeId>,
    foot: (Planar, Extent3d),
    size: f64,
}

impl Unread {
    /// Carries on under the convex blend the sides of the boss of `features` that has this foot, kept for a
    /// blend that adds material: its bores are cuts of their own there, so they say nothing of its sides. A
    /// boss whose sides stand upright on a foot that is read goes on under it as it is.
    ///
    /// # Errors
    ///
    /// [`KeepError::SidesNotTold`] where the boss leaves its foot's column and is not read so either; those of
    /// [`feature`].
    fn read(
        self,
        body: &Brep,
        features: &mut [Feature],
        asked: &BTreeSet<scx_brep::EdgeId>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let mut walk = Walk::new(budget, cx.stop);
        let mut foot = Vec::new();
        if let Some(e) = self.rim.first().and_then(|&e| body.edge(e)) {
            for fin in e.fins() {
                walk.step()?;
                foot.push(fin.face);
            }
        }
        let mut found = None;
        for k in features.iter_mut() {
            walk.step()?;
            if k.support != self.support {
                continue;
            }
            // of a boss on several feet, the one on this foot
            let here = |c: &&Column| c.adds && c.footbox == self.foot.1;
            let Some(c) = k.column.as_ref().filter(here) else {
                continue;
            };
            walk.steps(c.walls.len())?;
            if c.walls.iter().any(|w| foot.contains(w)) {
                found = Some(k);
                break;
            }
        }
        let Some(k) = found else {
            return Ok(());
        };
        let leaves = k.column.as_ref().is_some_and(|c| c.over.is_some());
        if !leaves && k.column.as_ref().is_some_and(|c| c.alone.is_none()) {
            return Ok(());
        }
        let (planar, footbox) = self.foot;
        let read = feature(
            body,
            self.support,
            (self.at, &self.rim, true),
            None,
            asked,
            (Some(planar), footbox),
            (self.size, false, true, true),
            budget,
            cx,
        )?;
        match read.and_then(|f| f.column) {
            Some(column) => k.column = Some(column),
            None if leaves => {
                return Err(InsertError::Kept {
                    face: self.support,
                    cause: KeepError::SidesNotTold {
                        support: self.support,
                        sides: k.faces.clone(),
                    },
                });
            }
            None => {}
        }
        Ok(())
    }
}

/// Makes one of a boss read twice, under a blend that takes material away and under one that adds: the
/// feature of `features` it is already, and `new` with its `bores`. It goes on under its foot as the first
/// carries it, and its bores go up through the fill of the second, whichever was asked first (scx issue
/// 3805: the boss kept as the first reads it alone has its bores filled). `new` and `bores` are left with
/// what is to be added to `features`: the bores, where they are not there yet. Gives a face of the boss, or
/// `None` where `new` is no such boss.
///
/// # Errors
///
/// A spent budget and a stop.
fn one_of_two(
    features: &mut [Feature],
    new: &mut Feature,
    bores: &[Feature],
    walk: &mut Walk<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let Some((adds, foot)) = new.column.as_ref().map(|c| (c.adds, c.footbox)) else {
        return Ok(None);
    };
    let Some(&any) = new.faces.first() else {
        return Ok(None);
    };
    let mut found = None;
    for (i, k) in features.iter().enumerate() {
        walk.step()?;
        // on the same foot: a boss may stand on several
        let twice = |c: &Column| c.adds != adds && c.footbox == foot;
        if k.support == new.support && k.column.as_ref().is_some_and(twice) {
            walk.steps(k.faces.len())?;
            if k.faces.contains(&any) {
                found = Some(i);
                break;
            }
        }
    }
    let Some(k) = found.and_then(|i| features.get_mut(i)) else {
        return Ok(None);
    };
    if adds {
        for b in bores {
            walk.steps(b.faces.len())?;
        }
        let own: BTreeSet<FaceId> = bores.iter().flat_map(|b| b.faces.iter().copied()).collect();
        walk.steps(k.faces.len())?;
        k.faces.retain(|f| !own.contains(f));
        k.mouths = core::mem::take(&mut new.mouths);
    } else {
        k.column = new.column.take();
    }
    Ok(k.faces.first().copied())
}

/// Refuses a bore that crosses the corner to a mouth that is not told and that no other cut's prism opens.
fn carried_or_refused(f: &Feature) -> Result<(), InsertError> {
    let waits = f.through.as_ref().filter(|t| t.opened.is_none());
    match waits.and_then(|t| t.crossing) {
        Some(c) if !c.told => Err(not_carried(
            f.support,
            c.face,
            &f.faces.iter().copied().collect(),
        )),
        _ => Ok(()),
    }
}

/// Marks each cut whose mouth lies whole in the prism of a cut in the other face of one asked
/// edge as [`Through::opened`] (row PF8696): a hole through the floor of a wall that leans over it
/// may nick the wall too. That hole's prism takes all the fill there is over the nick's mouth,
/// so the nick is open already, and a prism of its own, square to the wall, would go on
/// across the hole and take fill on its far side.
///
/// The two mouths lie on the faces of one concave edge, so the one can lie in the other's prism
/// only where the faces meet at less than a right angle, and never each in the other's: seen
/// square to either face, a mouth on the other comes nearer the edge. A mouth of a cut that goes on along its
/// own walls ([`Goes::Slanting`]) is opened so only where the other runs along the same line. Where the middle
/// of its mouth lies in the prism of one that runs another way it is marked as [`Through::ends_in_other`] instead.
///
/// Mouths may lie so in a row, each in the next one's prism, and the first need not lie in the last's:
/// only a cut that keeps its own prism opens another, so every second one of such a row does.
///
/// # Errors
///
/// [`InsertError::Kept`] where it is not told whether the one lies in the other, or which of two
/// opens the other; a spent budget and a stop.
fn open_into_others(
    features: &mut [Feature],
    of_edge: &[scx_brep::EdgeId],
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let mouths: Vec<scx_brep::EdgeId> = features
        .iter()
        .filter_map(|f| Some(f.through.as_ref()?.crossing?.mouth))
        .collect();
    // for each cut, those whose prisms hold its mouth
    let mut over: Vec<(usize, FaceId, Vec<usize>)> = Vec::new();
    let mut ending: Vec<usize> = Vec::new();
    for (i, (f, edge)) in features.iter().zip(of_edge).enumerate() {
        // a bore across the corner is open along its own axis, by its own prism or its other mouth's; one whose other
        // mouth is no kept cut's (in a counterbore's shoulder) by a wider prism along that axis too (row PF8899)
        let alone = |t: &&Through| {
            t.crossing
                .is_none_or(|c| !c.told || !mouths.contains(&c.other))
        };
        let Some(mouth) = f.through.as_ref().filter(alone) else {
            continue;
        };
        let mut by = Vec::new();
        for (k, (g, _)) in features
            .iter()
            .zip(of_edge)
            .enumerate()
            .filter(|(_, (_, e))| *e == edge)
        {
            let Some(prism) = g
                .through
                .as_ref()
                .filter(|t| t.opened.is_none() && g.support != f.support)
            else {
                continue;
            };
            // a cut in a boss's top is no mouth on a face of the edge
            if mouth.base != f.support {
                continue;
            }
            // one that runs on along its own walls leaves the prism of a cut that runs another way
            let lines = [mouth, prism].map(|t| Vec3::from(t.frame.z()));
            let not_told = |why| match why {
                RegionBooleanError::Exhausted(x) => InsertError::Exhausted(x),
                RegionBooleanError::Stopped => InsertError::Stopped,
                why => InsertError::Kept {
                    face: f.support,
                    cause: KeepError::MouthNotTold {
                        support: f.support,
                        other: g.support,
                        why,
                    },
                },
            };
            if lines[0].cross(lines[1]).length() * mouth.far > res.zone().mm() {
                if let Some(middle) = mouth.middle
                    && prism.base == g.support
                {
                    Walk::new(budget, cx.stop).steps(prism.segs.len())?;
                    if in_footprint(prism, middle, res).map_err(not_told)? {
                        ending.push(i);
                    }
                }
                if mouth.goes == Goes::Slanting {
                    continue;
                }
            }
            if let Some(c) = mouth.crossing {
                // read square to its own run, so it is told only along that; the prism may start in a boss's end
                let (from, up) = (prism.frame.origin(), Vec3::from(prism.frame.z()));
                let to = mouth.frame.origin() - from;
                if to.dot(up) <= 0.0 || c.run.cross(up).length() * to.length() > res.zone().mm() {
                    continue;
                }
            } else if prism.base != g.support {
                continue;
            }
            budget.charge(1)?;
            if mouth_in_prism(mouth, prism, res, budget, cx).map_err(not_told)? {
                by.push(k);
            }
        }
        if !by.is_empty() {
            over.push((i, f.support, by));
        }
    }
    for i in ending {
        if let Some(t) = features.get_mut(i).and_then(|f| f.through.as_mut()) {
            t.ends_in_other = true;
        }
    }
    // a prism that is not built opens nothing: a cut is told only once all over it are, and is opened
    // by one of them that has its prism
    while !over.is_empty() {
        let waits: Vec<usize> = over.iter().map(|(i, _, _)| *i).collect();
        let (told, left): (Vec<_>, Vec<_>) = over
            .into_iter()
            .partition(|(_, _, by)| !by.iter().any(|k| waits.contains(k)));
        if let (true, Some((_, support, by))) = (told.is_empty(), left.first()) {
            let other = by.iter().find_map(|&k| features.get(k));
            return Err(InsertError::Kept {
                face: *support,
                cause: KeepError::MouthNotTold {
                    support: *support,
                    other: other.map_or(*support, |g| g.support),
                    why: RegionBooleanError::Undecided,
                },
            });
        }
        for (i, _, by) in told {
            let built = |k: &usize| {
                let t = features.get(*k).and_then(|g| g.through.as_ref());
                t.is_some_and(|t| t.opened.is_none())
            };
            let opener = by.into_iter().find(built);
            if let Some(t) = features.get_mut(i).and_then(|f| f.through.as_mut()) {
                t.opened = opener;
                if opener.is_some() {
                    t.crossing = None;
                }
            }
        }
        over = left;
    }
    Ok(())
}

/// Whether `p`, seen along the prism of the cut `prism`, lies in its footprint or on its rim, to within the zone.
///
/// # Errors
///
/// [`RegionBooleanError::Undecided`] where that is not told.
fn in_footprint(
    prism: &Through,
    p: Point3,
    res: scx_num::units::Resolution,
) -> Result<bool, RegionBooleanError> {
    let d = p - prism.frame.origin();
    let at = Point2::new(
        d.dot(Vec3::from(prism.frame.x())),
        d.dot(Vec3::from(prism.frame.y())),
    );
    let foot = Region::new(prism.segs.clone(), Vec::new(), res)
        .map_err(|_| RegionBooleanError::Undecided)?;
    let place = foot
        .classify(at)
        .map_err(|_| RegionBooleanError::Undecided)?;
    Ok(place != Place::Outside)
}

/// Whether the mouth of the cut `mouth` lies whole in the prism `prism` on another plane, to
/// within the zone: seen along that prism, nothing of it is left of the prism's footprint.
///
/// # Errors
///
/// Those of the plane Boolean, asked only where the mouth's box lies in the footprint's.
fn mouth_in_prism(
    mouth: &Through,
    prism: &Through,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, RegionBooleanError> {
    let zone = res.zone().mm();
    let Some(seen) = seen_along(&mouth.segs, &mouth.frame, &prism.frame, zone) else {
        return Ok(false);
    };
    let hull = |segs: &[Segment]| {
        let mut hull = scx_num::extent2d::Hull2d::EMPTY;
        for s in segs {
            hull.add_extent(s.bounds()?);
        }
        hull.finish()
    };
    let within = hull(&seen)
        .zip(hull(&prism.segs))
        .is_some_and(|(a, b)| a.is_contained_by(&b, zone));
    if !within {
        return Ok(false);
    }
    let region = |segs: Vec<Segment>| {
        Region::new(segs, Vec::new(), res).map_err(|_| RegionBooleanError::Undecided)
    };
    let (seen, foot) = (region(seen)?, region(prism.segs.clone())?);
    let left = scx_planar::boolean(&[&seen], &[&foot], RegionOp::Subtract, res, budget, cx.stop)?;
    Ok(left.is_empty())
}

/// The stations [`clear_station`] looks at: every 32nd of the edge.
const STATIONS: u32 = 32;

/// A parameter of the edge `curve` over `interval`, running `along`, whose section meets no loop
/// of `faces` but those that hold an asked edge: the middle where it is clear, else the clear one
/// nearest it among the edge's [`STATIONS`] parts, 1/32 and 31/32 the last. `None`, the middle,
/// where none is.
///
/// A hint of where to read the contact, not a proof that the section is clear: a loop is read by
/// its box, one without a box is passed over, and the signs are plain floats without a margin.
/// The feature is judged over its own footprint, wherever the contact was read.
fn clear_station(
    body: &Brep,
    faces: [FaceId; 2],
    asked: &BTreeSet<scx_brep::EdgeId>,
    along: Along,
    curve: &Curve,
    interval: Extent1d,
) -> Option<f64> {
    let boxes: Vec<Extent3d> = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::loops)
        .filter(|l| l.uses().all(|u| !asked.contains(&u.edge().id())))
        .filter_map(loop_box)
        .collect();
    // the section's plane at `p`, by its normal: across a line, or through a rim's axis, where
    // it is the half on `p`'s side
    let clear = |t: f64| {
        let p = curve.point(t);
        boxes.iter().all(|b| {
            let (normal, out) = match along {
                Along::Line(dir) => (dir, None),
                Along::Ring { centre, axis } | Along::Arc { centre, axis, .. } => {
                    (axis.cross(p - centre), Some((centre, p - centre)))
                }
            };
            let at = b.corners().map(|c| (c - p).dot(normal));
            at.iter().all(|h| *h > 0.0)
                || at.iter().all(|h| *h < 0.0)
                || out.is_some_and(|(centre, out)| {
                    b.corners().iter().all(|c| (*c - centre).dot(out) < 0.0)
                })
        })
    };
    let mid = STATIONS / 2;
    (0..mid)
        .flat_map(|k| [mid - k, mid + k])
        .map(|k| {
            let w = f64::from(k) / f64::from(STATIONS);
            interval.min() + (interval.max() - interval.min()) * w
        })
        .find(|&t| clear(t))
}

/// How an asked edge runs, where this module reads its band ([`ahead`]).
#[derive(Clone, Copy)]
enum Along {
    /// A straight edge between two faces each a plane or a cylinder about a line along the
    /// edge (the round is the same in every section): its direction.
    Line(Vec3),
    /// A closed circle on a plane square to its axis, its other face turning about that axis
    /// (a rim): the round is the same in every section, so its contact on the plane is a
    /// circle about the axis.
    Ring {
        /// The circle's centre.
        centre: Point3,
        /// Its axis.
        axis: Vec3,
    },
    /// A finite rim on a cylinder. The radius to its middle distinguishes the two
    /// arcs with the same ends, even for a half turn or an interval across the seam.
    Arc {
        centre: Point3,
        axis: Vec3,
        middle: Vec3,
    },
}

impl Along {
    /// How the edge of `ends` along `curve` over `interval`, on the `line` of that direction where it is
    /// straight ([`Lines`]), runs between two surfaces; `None` for any other edge.
    fn of(
        zone: f64,
        (ends, line): ([scx_brep::VertexId; 2], Option<Vec3>),
        curve: &Curve,
        interval: Extent1d,
        [sa, sb]: [&Surface; 2],
    ) -> Option<Self> {
        if let Some(dir) = line {
            // a plane, or a cylinder about a line along the edge: the same in every section
            let length = (curve.point(interval.max()) - curve.point(interval.min())).length();
            let tilt = zone / length.max(zone);
            let along = |s: &Surface| match s {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => Vec3::from(c.frame().z()).cross(dir).length() <= tilt,
                _ => false,
            };
            return (along(sa) && along(sb)).then_some(Self::Line(dir));
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        let (centre, z) = (c.frame().origin(), c.frame().z());
        let axis = Vec3::from(z);
        let radius = c.radius().mm();
        // a plane square to the axis on one side, a surface about the axis on the other
        let square = |s: &Surface| match s {
            Surface::Plane(p) => Vec3::from(p.frame().z()).cross(axis).length() <= zone / radius,
            _ => false,
        };
        let about = |s: &Surface| {
            scx_surface::turns_about(s, centre, z, Length::from_mm(zone), Length::from_mm(radius))
        };
        if !((square(sa) && about(sb)) || (square(sb) && about(sa))) {
            return None;
        }
        if ends[0] == ends[1] {
            return Some(Self::Ring { centre, axis });
        }
        if interval.length() >= core::f64::consts::TAU
            || !(matches!(sa, Surface::Cylinder(_)) || matches!(sb, Surface::Cylinder(_)))
        {
            return None;
        }
        let middle = (curve.point(interval.mid()) - centre).normalized()?;
        Some(Self::Arc {
            centre,
            axis,
            middle: middle.into(),
        })
    }
}

/// Whether loop `at` of `face`, a plane or a net proved one, goes round its point `p`: read by
/// itself, as a hole's loop bounds the plane outside it. A point it does not tell, on the loop,
/// counts as inside it; one not on the face's surface, as a net's that ends short of it, as outside.
///
/// # Errors
///
/// A spent budget and a stop, from the inversion of `p` on a net.
fn goes_round(
    face: &scx_brep::Face<'_>,
    at: usize,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let rec = face.record();
    let uv = if let Surface::Plane(plane) = face.surface() {
        let (o, f) = (p - plane.frame().origin(), plane.frame());
        Point2::new(o.dot(*f.x()), o.dot(*f.y()))
    } else {
        match face.surface().invert(p, None, None, budget, cx.stop) {
            Ok(i) if i.foot().distance <= zone => i.foot().at,
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Ok(false),
        }
    };
    let Some(l) = rec.loops.get(at) else {
        return Ok(false);
    };
    let mut walk = Walk::new(budget, cx.stop);
    walk.steps(l.uses.len())?;
    let alone = scx_brep::FaceRecord::new(rec.surface.clone(), rec.sides, vec![l.clone()]);
    let mut pay = |units| walk.pay(units);
    let region = scx_brep::PaidRegion::read(alone, &mut pay)?;
    Ok(region.side(uv, &mut pay)? != Some(scx_brep::UvSide::Inside))
}

/// The feet, on `faces` in turn, of the ball of a convex rim's round as wide as
/// the bar it goes round, to `tol`: its centre stands still on the bar's axis, so the trace has no
/// station of it (row `PF9074`), and so of an equal chamfer as wide, a cone with its apex on the axis
/// (row `PF9444`). On the flat it touches the axis's point alone, and the band is
/// all of the flat; on the wall it touches the circle its size along the bar from the flat. `a`
/// is on `edge`. `None` for any other rim or size, a hole's among them: the flat's other loops
/// cross no edge, so one point of each says that it lies inside the rim.
fn still_feet(
    body: &Brep,
    edge: scx_brep::EdgeId,
    along: Along,
    faces: [(FaceId, &Surface); 2],
    size: &Size,
    a: Point3,
    tol: f64,
) -> Option<[Point3; 2]> {
    let Along::Ring { centre, axis } = along else {
        return None;
    };
    let (Size::Radius(r) | Size::Chamfer(Chamfer::Equal(r))) = size else {
        return None;
    };
    let r = r.mm();
    let radius = (a - centre).length();
    ((radius - r).abs() <= tol).then_some(())?;
    let (flat, _) = (faces.iter()).find(|(_, s)| matches!(s, Surface::Plane(_)))?;
    (faces.iter()).find(|(_, s)| matches!(s, Surface::Cylinder(_)))?;
    let flat = body.face(*flat)?;
    let inside = |l: scx_brep::Loop<'_>| {
        l.uses().any(|u| u.edge().id() == edge)
            || l.uses().next().is_some_and(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    let w = curve.point(interval.mid()) - centre;
                    (w - axis * w.dot(axis)).length() < radius
                }
                EdgeShape::Collapsed => false,
            })
    };
    flat.loops().all(inside).then_some(())?;
    // the part lies under the flat, and so does the wall of its convex rim
    let (_, out) = flat.outward_flat()?;
    let down = a - out * r;
    Some(faces.map(|(_, s)| {
        if matches!(s, Surface::Plane(_)) {
            centre
        } else {
            down
        }
    }))
}

/// The foot `back` from `p` along the unit vector `into`, where it is on the plane `face` with the frame `at`:
/// inside it, on its edge, or past that edge by within one resolution, including the boundary. The ball of a round
/// as high as its wall has its foot on the wall's edge, and it comes out past that by a rounding or not (scx
/// issue 3986). It says where a feature to be kept is looked for, and is no rule for what is thin enough to go.
fn foot_on(
    face: scx_brep::Face<'_>,
    at: &Frame,
    (p, into, back): (Point3, Vec3, f64),
    resolution: scx_num::units::Resolution,
) -> Option<Point3> {
    let on = |foot: Point3| {
        let o = foot - at.origin();
        let uv = Point2::new(o.dot(*at.x()), o.dot(*at.y()));
        !matches!(
            face.record().contains_uv(uv),
            None | Some(scx_brep::UvSide::Outside)
        )
    };
    let short = back - resolution.zone().mm();
    let foot = p + into * back;
    (on(foot) || (short > 0.0 && on(p + into * short))).then_some(foot)
}

/// The feet of a concave blend of `size` along a straight edge between two planes, in the section at `p`
/// on it, by the wedge there. `None` for any other edge, and where a foot lies off its
/// face: there the ball rolls on past the face, and its feet are others.
fn flat_feet(
    body: &Brep,
    edge: scx_brep::EdgeId,
    along: Along,
    faces: [(FaceId, &Surface); 2],
    (size, section): (&Size, scx_surface::blend::Section),
    p: Point3,
) -> Option<[Point3; 2]> {
    let Along::Line(_) = along else {
        return None;
    };
    let ids = faces.map(|(f, _)| f);
    let up = [
        crate::runout::outward(body, ids[0])?,
        crate::runout::outward(body, ids[1])?,
    ];
    // in the open wedge each face runs from the edge to the side the other one looks to
    let cos = up[0].dot(up[1]);
    let into = [
        (up[1] - up[0] * cos).normalized()?,
        (up[0] - up[1] * cos).normalized()?,
    ]
    .map(Vec3::from);
    let wedge = fmath::acos(into[0].dot(into[1]).clamp(-1.0, 1.0));
    let at = size.at_wedge(edge, ids, wedge, section).ok()?;
    let foot = |(id, surface): (FaceId, &Surface), into: Vec3, back: f64| {
        let Surface::Plane(plane) = surface else {
            return None;
        };
        let face = body.face(id)?;
        // a net proved a plane has parameters of its own
        if !matches!(face.surface(), Surface::Plane(_)) {
            return None;
        }
        foot_on(face, plane.frame(), (p, into, back), body.resolution())
    };
    let ([a, b], [to_a, to_b], [back_a, back_b]) = (faces, into, at.setbacks);
    Some([foot(a, to_a, back_a)?, foot(b, to_b, back_b)?])
}

/// The band on a support (a plane where `plane`, else `surface`) of a round running `along`
/// the edge `a`..`b` with its contact there at `foot` (module docs): a strip or a ring on a
/// plane, an arc on a cylinder along a straight edge, a slab on a cylinder or cone about a
/// rim's axis, clipped at both end rulings for an arc on a cylinder. `None` on any other
/// support. A law's band (`near`, at its greatest value over
/// a footprint, [`widest`]) is read on its near side ([`Across`]).
fn band_of(
    along: Along,
    plane: bool,
    surface: &Surface,
    (a, b): (Point3, Point3),
    foot: Point3,
    zone: f64,
    near: bool,
) -> Option<Band> {
    match (along, plane, surface) {
        (Along::Line(dir), true, _) => {
            let across = if near {
                Across::Near(false)
            } else {
                Across::Whole
            };
            Some(Band::strip(a, b, dir, foot, across))
        }
        (Along::Ring { centre, axis }, true, _) => Some(Band::ring(centre, axis, a, foot, near)),
        (Along::Line(dir), false, Surface::Cylinder(c)) => {
            Band::arc(a, b, dir, foot, c.frame().origin(), zone, near)
        }
        (Along::Ring { centre, axis }, false, Surface::Cylinder(_) | Surface::Cone(_)) => {
            Some(Band::slab(centre, axis, a, foot, near))
        }
        (
            Along::Arc {
                centre,
                axis,
                middle,
            },
            false,
            Surface::Cylinder(_),
        ) if !near => Some(Band::rim_arc(centre, axis, middle, a, b, foot)),
        _ => None,
    }
}

/// The box of loop `l`'s edges; `None` where an edge has none.
fn loop_box(l: scx_brep::Loop<'_>) -> Option<Extent3d> {
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    for u in l.uses() {
        boxed.add_extent(u.edge().bounding_box()?);
    }
    boxed.finish()
}

/// The constant size of the law `l`'s greatest value (a bound from its certified range) over
/// the span of the edge `edge` (of `ends`, along `curve` over `interval`, from `a`) a
/// footprint of box `footbox` lies along: on a [`Curve::Line`] the box's span along it, on a
/// [`Curve::Circle`] the box's span of angle about its axis (the box seen along the axis is
/// the hull of its corners, so its corners' angles bound it, where they span less than a half
/// turn); else, or past a half turn, the whole edge. The band of that size is as wide as the
/// law's anywhere over the footprint (its width grows with the size). `None` for a law not
/// on the edge or a range not read.
fn widest(
    l: &crate::EdgeLaw,
    edge: scx_brep::EdgeId,
    ends: [scx_brep::VertexId; 2],
    curve: &Curve,
    interval: Extent1d,
    a: Point3,
    footbox: Extent3d,
) -> Option<Size> {
    let (ta, tb) = (interval.min(), interval.max());
    let law = l.on(edge, curve, [ta, tb], ends).ok()?;
    let whole = vec![[ta, tb]];
    let spans = match curve {
        Curve::Line(_) => {
            let d = curve.point(tb) - a;
            let length = d.length();
            if length.is_nan() || length <= 0.0 {
                whole
            } else {
                let dir = d / length;
                let (lo, hi) = footbox
                    .corners()
                    .into_iter()
                    .map(|c| ((c - a).dot(dir) / length).clamp(0.0, 1.0))
                    .fold((1.0_f64, 0.0_f64), |(lo, hi), s| (lo.min(s), hi.max(s)));
                vec![[ta + lo * (tb - ta), ta + hi.max(lo) * (tb - ta)]]
            }
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, x, y): (Point3, Vec3, Vec3) = (f.origin(), f.x().into(), f.y().into());
            let sign = c.sense().sign();
            let mut angles = Vec::with_capacity(8);
            for p in footbox.corners() {
                let w = p - o;
                let (u, v) = (w.dot(x), sign * w.dot(y));
                if fmath::hypot(u, v) <= 0.0 {
                    angles.clear();
                    break;
                }
                angles.push(fmath::atan2(v, u));
            }
            angles.sort_by(f64::total_cmp);
            // the least arc holding every angle: the circle less its widest gap
            let turn = 2.0 * core::f64::consts::PI;
            let gap = |i: usize| match (angles.get(i), angles.get(i + 1)) {
                (Some(p), Some(q)) => q - p,
                (Some(p), None) => angles.first().map_or(turn, |q| q + turn - p),
                _ => 0.0,
            };
            let widest_gap = (0..angles.len()).max_by(|&i, &j| gap(i).total_cmp(&gap(j)));
            match widest_gap {
                Some(i) if turn - gap(i) < 0.5 * turn => {
                    let start = angles.get((i + 1) % angles.len()).copied().unwrap_or(0.0);
                    let len = turn - gap(i);
                    // into the edge's parameter, a turn from `ta`
                    let t0 = ta + (start - ta).rem_euclid(turn);
                    let mut out = vec![[t0, (t0 + len).min(tb)]];
                    if t0 + len > tb {
                        out.push([ta, ta + (t0 + len - tb)]);
                    }
                    out
                }
                _ => whole,
            }
        }
        _ => whole,
    };
    let mut most = f64::NEG_INFINITY;
    for [t0, t1] in spans {
        let r = law.range(t0, t1.max(t0))?;
        most = most.max(r.lo).max(r.hi);
    }
    if !(most.is_finite() && most > 0.0) {
        return None;
    }
    let size = Length::from_mm(most);
    Some(match l.measure() {
        scx_surface::blend::Measure::Radius => Size::Radius(size),
        scx_surface::blend::Measure::ChordWidth => Size::ChordWidth(size),
    })
}

/// The part of a support a round takes (its band). The round is the same in every section
/// ([`Along`]), so its band runs between the asked edge and the line of the ball's contact,
/// both the section's points carried along the edge or turned about the axis.
enum Band {
    /// An intersection of slabs, each the points whose distance from `at` along a unit
    /// direction lies in a span: a straight round's on a plane (along the edge between its
    /// ends, and across from the edge to the contact line), a straight round's on a cylinder
    /// about a line along the edge (along the edge between its ends, and on the far side from
    /// the axis of the plane through the edge and the contact line: on the cylinder that is
    /// the arc between them, short of a half turn), and a rim round's on a cylinder or cone
    /// about the rim's axis (along the axis between the rim's circle and the contact's,
    /// and on the arc's side of the chord for a partial rim on a cylinder).
    Slabs {
        /// The point the slabs are measured from, on the support.
        at: Point3,
        /// A direction in the support at `at`, the x of a planar footprint's frame.
        x: Vec3,
        /// Each slab's unit direction and span.
        slabs: Vec<(Vec3, [f64; 2])>,
        /// How the last slab (across from the edge) is read.
        across: Across,
    },
    /// A rim round's on its plane: the ring between the edge's circle and the circle of the
    /// ball's contact.
    Ring {
        /// The circles' centre.
        centre: Point3,
        /// Their axis.
        axis: Vec3,
        /// A direction square to the axis.
        x: Vec3,
        /// The ring's inner and outer radius.
        radii: [f64; 2],
        /// For a law's band, read on its near side: whether the edge's circle is the outer
        /// one (`None`: the footprint lies whole in the ring).
        near: Option<bool>,
    },
}

/// How a band's last slab, the one across from the edge, keeps a footprint ([`Band::holds`]).
#[derive(Clone)]
enum Across {
    /// Whole inside, by more than the zone each side.
    Whole,
    /// A law's strip: across from the edge the footprint starts inside the law's greatest
    /// width over its span along the edge, and runs on as it likes.
    Law(LawWidth),
    /// A law's band at its greatest value over the footprint ([`widest`]): the footprint's
    /// near side, the one towards the edge (at the slab's high end where `true`), lies inside
    /// by more than the zone; its far side runs on as it likes (astride, as [`Self::Law`]).
    Near(bool),
    /// A law's arc on a cylinder at its greatest value over the footprint: some of the
    /// footprint lies past the plane through the edge and the contact ruling, inside the arc
    /// (on the support the arc is the set of points past that plane, so its near side then
    /// does too).
    Cap,
}

/// A law's band width along a straight edge between planes: the setback at the wedge is the
/// law's value times `per` ([`crate::size::law_at_wedge`]: a radius over `tan(a / 2)`, a chord
/// width over `2 sin(a / 2)`), and the edge parameter is `t0 + s dt` at `s` along the band.
#[derive(Debug, Clone)]
pub(crate) struct LawWidth {
    law: scx_surface::blend::Law,
    t0: f64,
    dt: f64,
    per: f64,
}

impl LawWidth {
    /// The width of the law `l` asked on `edge` (of `ends`, along `curve` over `interval` in
    /// direction `dir` from `a`), at the wedge between the feet of `contact`; `None` for an
    /// edge that is not a [`Curve::Line`], a law not on it, or a wedge or value that gives no
    /// setback.
    #[allow(clippy::too_many_arguments)]
    fn of(
        l: &crate::EdgeLaw,
        edge: scx_brep::EdgeId,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: Extent1d,
        dir: Vec3,
        contact: &crate::trace::Contact,
        a: Point3,
    ) -> Option<Self> {
        let into = |foot: Point3| {
            let w = foot - a;
            let across = w - dir * w.dot(dir);
            let n = across.length();
            (n > 0.0).then(|| across / n)
        };
        let feet = contact.station.feet();
        let (b0, b1) = (into(*feet.first()?)?, into(*feet.get(1)?)?);
        let wedge = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
        // the band runs from `a` along `dir`
        let length = (curve.point(interval.max()) - a).dot(dir);
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        Self::at_wedge(l, edge, ends, curve, interval, a, wedge)
    }

    /// [`Self::of`] across a wedge of angle `wedge` (radians) the caller has read (the wall's
    /// foot judgement, [`crate::insert`]'s `WallBand`, row PF5612).
    pub(crate) fn at_wedge(
        l: &crate::EdgeLaw,
        edge: scx_brep::EdgeId,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: Extent1d,
        a: Point3,
        wedge: f64,
    ) -> Option<Self> {
        let Curve::Line(_) = curve else {
            return None;
        };
        let (ta, tb) = (interval.min(), interval.max());
        let law = l.on(edge, curve, [ta, tb], ends).ok()?;
        let length = (curve.point(tb) - a).length();
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        // the setback is linear in the law's value: read it where the law is at its middle
        let tm = 0.5 * (ta + tb);
        let at = crate::size::law_at_wedge(&law, edge, tm, wedge).ok()?;
        let per = at.setbacks[0] / law.at(tm);
        per.is_finite().then_some(Self {
            law,
            t0: ta,
            dt: (tb - ta) / length,
            per,
        })
    }

    /// The greatest width over `along` (band measures), a bound from the law's certified
    /// range there; `None` where the range is not read.
    pub(crate) fn greatest(&self, along: [f64; 2]) -> Option<f64> {
        let [t0, t1] = along.map(|s| self.t0 + s * self.dt);
        let range = self.law.range(t0.min(t1), t0.max(t1))?;
        Some((range.lo * self.per).max(range.hi * self.per))
    }
}

/// What a footprint reaches, in its band's measures: for slabs, its span along each slab's
/// direction; for a ring, its least and greatest distance from the axis.
struct Reach(Vec<[f64; 2]>);

impl Reach {
    const NONE: [f64; 2] = [f64::INFINITY, f64::NEG_INFINITY];

    fn of(band: &Band) -> Self {
        match band {
            Band::Slabs { slabs, .. } => Self(vec![Self::NONE; slabs.len()]),
            Band::Ring { .. } => Self(vec![Self::NONE]),
        }
    }
}

/// `span` grown to hold `lo..hi`.
fn grow(span: &mut [f64; 2], lo: f64, hi: f64) {
    *span = [span[0].min(lo), span[1].max(hi)];
}

impl Band {
    /// A straight round's band on a plane: from the edge `a`..`b` along `dir` to the contact
    /// line through `foot`, its far slab read as `across` says (a law's band narrows and
    /// widens along the edge).
    fn strip(a: Point3, b: Point3, dir: Vec3, foot: Point3, across: Across) -> Self {
        let w = foot - a;
        let off = w - dir * w.dot(dir);
        let width = off.length();
        let into = if width > 0.0 { off / width } else { off };
        let (s, t) = (0.0_f64, (b - a).dot(dir));
        Self::Slabs {
            at: a,
            x: dir,
            slabs: vec![(dir, [s.min(t), s.max(t)]), (into, [0.0, width])],
            across,
        }
    }

    /// A straight round's band on a cylinder about the line through `origin` along `dir`
    /// (the edge's): from the edge `a`..`b` to the contact ruling through `foot`, the arc
    /// between them being on the far side from the axis of the plane through both rulings.
    /// `None` where that plane holds the axis or lies within `zone` of it at the rulings (a
    /// half turn or more, or no width). A law's (`near`) is read as [`Across::Cap`].
    #[allow(clippy::too_many_arguments)]
    fn arc(
        a: Point3,
        b: Point3,
        dir: Vec3,
        foot: Point3,
        origin: Point3,
        zone: f64,
        near: bool,
    ) -> Option<Self> {
        let edge = a + dir * (foot - a).dot(dir);
        let chord = foot - edge;
        let n = dir.cross(chord);
        let len = n.length();
        if len <= zone {
            return None;
        }
        let n = n / len;
        let w = edge - origin;
        let axis_foot = origin + dir * w.dot(dir);
        // the axis lies on the near side; at the plane it is a half turn
        let side = (axis_foot - edge).dot(n);
        if side.abs() <= zone {
            return None;
        }
        let n = if side > 0.0 { -n } else { n };
        let (s, t) = ((a - edge).dot(dir), (b - edge).dot(dir));
        Some(Self::Slabs {
            at: edge,
            x: dir,
            slabs: vec![(dir, [s.min(t), s.max(t)]), (n, [0.0, f64::INFINITY])],
            across: if near { Across::Cap } else { Across::Whole },
        })
    }

    /// A rim round's band on a cylinder or cone about `axis` through `centre`: between the
    /// heights along the axis of the edge's point `on` and of the contact `foot`. A law's
    /// (`near`) is read on its near side, the edge's height.
    fn slab(centre: Point3, axis: Vec3, on: Point3, foot: Point3, near: bool) -> Self {
        let (h, k) = ((on - centre).dot(axis), (foot - centre).dot(axis));
        Self::Slabs {
            at: centre,
            x: axis,
            slabs: vec![(axis, [h.min(k), h.max(k)])],
            across: if near {
                Across::Near(h >= k)
            } else {
                Across::Whole
            },
        }
    }

    /// On the cylinder, the plane through the end rulings cuts out precisely the arc
    /// on the side of its middle. The projection of either end on that radius is
    /// R cos(half the sweep), negative for a major arc. Test the whole mouth against
    /// that plane as well as against the two heights (#2064).
    fn rim_arc(
        centre: Point3,
        axis: Vec3,
        middle: Vec3,
        a: Point3,
        b: Point3,
        foot: Point3,
    ) -> Self {
        let chord = (a - centre).dot(middle).max((b - centre).dot(middle));
        let h = (a - centre).dot(axis);
        let k = (foot - centre).dot(axis);
        Self::Slabs {
            at: centre,
            x: axis,
            slabs: vec![
                (middle, [chord, f64::INFINITY]),
                (axis, [h.min(k), h.max(k)]),
            ],
            across: Across::Whole,
        }
    }

    /// The ring about `axis` through `centre`, between the circle through `on` and the one
    /// through `foot`. A law's (`near`) is read on its near side, the edge's circle.
    fn ring(centre: Point3, axis: Vec3, on: Point3, foot: Point3, near: bool) -> Self {
        let off = |p: Point3| {
            let w = p - centre;
            w - axis * w.dot(axis)
        };
        let (edge, contact) = (off(on), off(foot).length());
        let r = edge.length();
        let x = if r > 0.0 { edge / r } else { edge };
        // a contact circle that is the axis's point bounds nothing: the band is all of the flat
        // inside the edge
        let lo = if contact > 0.0 {
            r.min(contact)
        } else {
            f64::NEG_INFINITY
        };
        Self::Ring {
            centre,
            axis,
            x,
            radii: [lo, r.max(contact)],
            near: near.then_some(r >= contact),
        }
    }

    /// This band with its contact line moved out by three times the `zone`, so that
    /// [`Self::holds`] takes a footprint reaching to twice the zone past the contact line, whose
    /// foot is `foot`: one the insert reads as touching it (row PF7372; two curves that overlap
    /// by up to twice the reach are within it of a line between them, one meeting and not two). `None` for a law's band and
    /// for one on a cylinder along the edge, whose slab does not tell the contact ruling from
    /// the edge.
    fn reaching(&self, foot: Point3, zone: f64) -> Option<Self> {
        let out = |[lo, hi]: [f64; 2], at: f64| {
            if (at - lo).abs() < (at - hi).abs() {
                [lo - 3.0 * zone, hi]
            } else {
                [lo, hi + 3.0 * zone]
            }
        };
        match self {
            Self::Slabs {
                at,
                x,
                slabs,
                across: Across::Whole,
            } => {
                let mut slabs = slabs.clone();
                let (u, span) = slabs.last_mut()?;
                if !span[1].is_finite() {
                    return None;
                }
                *span = out(*span, (foot - *at).dot(*u));
                Some(Self::Slabs {
                    at: *at,
                    x: *x,
                    slabs,
                    across: Across::Whole,
                })
            }
            &Self::Ring {
                centre,
                axis,
                x,
                radii,
                near: None,
            } => {
                let w = foot - centre;
                let r = (w - axis * w.dot(axis)).length();
                if !radii[0].is_finite() {
                    return None;
                }
                Some(Self::Ring {
                    centre,
                    axis,
                    x,
                    radii: out(radii, r),
                    near: None,
                })
            }
            _ => None,
        }
    }

    /// A point of the support where the footprint's frame stands, and that frame's x.
    fn frame_at(&self) -> (Point3, Vec3) {
        match *self {
            Self::Slabs { at, x, .. } => (at, x),
            Self::Ring { centre, x, .. } => (centre, x),
        }
    }

    /// `reach` grown by the segment `p`..`q`.
    fn line(&self, p: Point3, q: Point3, reach: &mut Reach) {
        match self {
            Self::Slabs { at, slabs, .. } => {
                for v in [p, q] {
                    for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                        let s = (v - *at).dot(*u);
                        grow(span, s, s);
                    }
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let off = |v: Point3| {
                    let w = v - centre;
                    w - axis * w.dot(axis)
                };
                let (a, b) = (off(p), off(q));
                let near =
                    scx_num::line::distance_to_segment(Point3::ORIGIN, a.to_point(), b.to_point());
                if let Some(span) = reach.0.first_mut() {
                    grow(span, near, a.length().max(b.length()));
                }
            }
        }
    }

    /// `reach` grown by the circle of radius `r` about `c` square to the unit `n`: along a
    /// unit direction `u` it spans `c·u ± r sqrt(1 - (n·u)²)` exactly; about a rim's axis (a
    /// circle in the ring's plane) it lies from `|d - r|` to `d + r`, `d` its centre's distance:
    /// one that goes round the axis keeps clear of it (row `PF9205`).
    fn disc(&self, c: Point3, n: Vec3, r: f64, reach: &mut Reach) {
        match self {
            Self::Slabs { at, slabs, .. } => {
                for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                    let s = (c - *at).dot(*u);
                    let nu = n.dot(*u);
                    let h = r * (1.0 - nu * nu).max(0.0).sqrt();
                    grow(span, s - h, s + h);
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let w = c - centre;
                let d = (w - axis * w.dot(axis)).length();
                if let Some(span) = reach.0.first_mut() {
                    grow(span, (d - r).abs(), d + r);
                }
            }
        }
    }

    /// `reach` grown by the whole ellipse `c + a cos φ x + b sin φ y` (`x` and `y` its unit
    /// axes). Along a unit direction `u` the ellipse spans `c·u ± sqrt((a x·u)² + (b y·u)²)`
    /// exactly; about a rim's axis it lies within its longer semi-axis of its centre, and no
    /// nearer to that than its shorter one.
    fn ellipse(&self, c: Point3, (x, a): (Vec3, f64), (y, b): (Vec3, f64), reach: &mut Reach) {
        let half = |u: Vec3| fmath::hypot(a * x.dot(u), b * y.dot(u));
        match self {
            Self::Slabs { at, slabs, .. } => {
                for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                    let (s, h) = ((c - *at).dot(*u), half(*u));
                    grow(span, s - h, s + h);
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let w = c - centre;
                let d = (w - axis * w.dot(axis)).length();
                let r = a.max(b);
                if let Some(span) = reach.0.first_mut() {
                    grow(span, (d - r).max(a.min(b) - d).max(0.0), d + r);
                }
            }
        }
    }

    /// Whether the band keeps a footprint of `reach`: it lies strictly inside, by more than
    /// `zone`; or, in a law's band ([`Across`], the ring's `near`), across from the edge it
    /// starts inside the law's greatest width over the footprint's span along the edge and
    /// runs on past the contact wherever it likes (astride: the pin's sections keep it
    /// whatever the size, and the Boolean's set is the same wherever the band misses it).
    fn holds(&self, reach: &Reach, zone: f64) -> bool {
        let inside = |x: f64, [lo, hi]: [f64; 2]| x > lo + zone && x < hi - zone;
        match self {
            Self::Slabs { slabs, across, .. } => {
                // a law's strip is read across once the footprint's span along the edge is
                // inside the ends (the slabs are tested in order)
                let along = reach.0.first();
                let last = slabs.len().saturating_sub(1);
                slabs.iter().zip(&reach.0).enumerate().all(
                    |(i, (&(_, [lo, hi]), r))| match across {
                        Across::Law(l) if i == 1 => along
                            .and_then(|s| l.greatest(*s))
                            .is_some_and(|most| inside(r[0], [lo, most])),
                        Across::Near(at_hi) if i == last => {
                            inside(if *at_hi { r[1] } else { r[0] }, [lo, hi])
                        }
                        Across::Cap if i == last => r[1] > lo + zone,
                        _ => r[0] > lo + zone && r[1] < hi - zone,
                    },
                )
            }
            Self::Ring { radii, near, .. } => reach.0.first().is_some_and(|r| match near {
                Some(outer) => inside(if *outer { r[1] } else { r[0] }, *radii),
                None => r[0] > radii[0] + zone && r[1] < radii[1] - zone,
            }),
        }
    }

    /// Whether the round's fill is told to keep off all of what `reach` was read of, but for the `zone`:
    /// across from the edge or past an end of it. A law's fill is read at its widest over the footprint, so
    /// `false` says that it may go over some.
    fn clears(&self, reach: &Reach, zone: f64) -> bool {
        let off = |[lo, hi]: [f64; 2], r: &[f64; 2]| r[1] <= lo + zone || r[0] >= hi - zone;
        match self {
            Self::Slabs { slabs, across, .. } => {
                let last = slabs.len().saturating_sub(1);
                (slabs.iter().zip(&reach.0).enumerate()).any(|(i, (&(_, [lo, hi]), r))| {
                    let hi = match across {
                        Across::Law(l) if i == last => reach.0.first().and_then(|s| l.greatest(*s)),
                        _ => Some(hi),
                    };
                    hi.is_some_and(|hi| off([lo, hi], r))
                })
            }
            Self::Ring { radii, .. } => reach.0.first().is_some_and(|r| off(*radii, r)),
        }
    }
}

/// The range of a value over a piece of a curve.
type ValueOver<'a> = dyn Fn(&Framed, [f64; 2], &Piece) -> [f64; 2] + 'a;

/// `reach` grown by the edge `curve` over `interval`, used from `p` to `q`, in `band`'s
/// measures: exact for a line, a whole circle or ellipse, and across a strip for an arc of one;
/// otherwise found by enclosures of the curve's pieces ([`crate::edge_reach`]), too small
/// by no more than the rounding of the frame change and the projection, which is not bounded here,
/// and too large by no more than a sixteenth of `zone` where that search is not cut short. An arc
/// is never read as its whole curve, which may run past the band where the arc does not (a boss
/// of two crossing cylinders, row `PF7036`). `None` for a NURBS whose weights are not all positive.
///
/// # Errors
///
/// A spent budget or a stop.
fn reaches(
    band: &Band,
    (curve, interval): (&Curve, Extent1d),
    (p, q): (Point3, Point3),
    zone: f64,
    reach: &mut Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<()>, InsertError> {
    let closed = (p - q).length() <= zone;
    match curve {
        Curve::Line(_) => {
            band.line(p, q, reach);
            return Ok(Some(()));
        }
        Curve::Circle(c) if closed => {
            band.disc(
                c.frame().origin(),
                c.frame().z().into(),
                c.radius().mm(),
                reach,
            );
            return Ok(Some(()));
        }
        Curve::Ellipse(el) if closed => {
            let f = el.frame();
            band.ellipse(
                f.origin(),
                (f.x().into(), el.semi_x().mm()),
                (f.y().into(), el.semi_y().mm()),
                reach,
            );
            return Ok(Some(()));
        }
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_) => {}
        Curve::Nurbs(n)
            if !n
                .weights()
                .is_some_and(|w| w.iter().any(|x| x.is_nan() || *x <= 0.0)) => {}
        _ => return Ok(None),
    }
    let (at, x_dir) = band.frame_at();
    let axis = match band {
        Band::Slabs { .. } => match x_dir.normalized() {
            Some(x) => x.any_perp().into(),
            None => return Ok(None),
        },
        Band::Ring { axis, .. } => *axis,
    };
    let Some(frame) = Frame::new(at, axis, x_dir) else {
        return Ok(None);
    };
    let Some(seen) = Framed::of(curve, interval, &frame) else {
        return Ok(None);
    };
    let tol = zone / 16.0;
    // the least of a value over the curve, by its range over a piece
    let mut least = |of: &ValueOver<'_>| {
        seen.least(tol, budget, stop, |c, over, piece| {
            let [lo, hi] = of(c, over, piece);
            if hi - lo <= tol {
                Found::At(lo)
            } else {
                Found::Above(lo)
            }
        })
        .map(|v| v.unwrap_or(f64::NEG_INFINITY))
    };
    match band {
        Band::Slabs { slabs, .. } => {
            for ((n, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                let n = Vec3::new(
                    n.dot(frame.x().into()),
                    n.dot(frame.y().into()),
                    n.dot(frame.z().into()),
                );
                let lo = least(&|c, over, _| c.along(over, n))?;
                let hi = -least(&|c, over, _| c.along(over, -n))?;
                grow(span, lo, hi);
            }
        }
        Band::Ring { .. } => {
            let off = |piece: &Piece| {
                let [x, y, _] = piece.spans;
                let [nx, ny] = [x, y].map(|s| s[0].max(-s[1]).max(0.0));
                let [fx, fy] = [x, y].map(|s| s[1].max(-s[0]));
                [fmath::hypot(nx, ny), fmath::hypot(fx, fy)]
            };
            let lo = least(&|_, _, piece| off(piece))?;
            let hi = -least(&|_, _, piece| {
                let [a, b] = off(piece);
                [-b, -a]
            })?;
            if let Some(span) = reach.0.first_mut() {
                grow(span, lo, hi);
            }
        }
    }
    Ok(Some(()))
}

/// The circle the loop `l` runs once round in two pieces or more, read as the one edge it is when
/// whole (row `PF9244`): taken arc by arc, a boss about a rim's own axis stands between two circles
/// of the band, where the whole foot goes round the axis and is no feature in it.
fn circle_in_pieces(l: scx_brep::Loop<'_>, zone: f64) -> Option<scx_curve::Circle> {
    let mut first: Option<scx_curve::Circle> = None;
    let (mut pieces, mut turn) = (0, 0.0);
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        if !crate::outline::one_circle(first.get_or_insert(*c), c, zone) {
            return None;
        }
        pieces += 1;
        turn += interval.length();
    }
    let c = first?;
    let short = (core::f64::consts::TAU - turn).abs() * c.radius().mm();
    (pieces > 1 && short <= zone).then_some(c)
}

/// Whether the loop `l` lies whole in `band`, by [`reaches`].
///
/// # Errors
///
/// A spent budget or a stop.
fn in_band(
    l: scx_brep::Loop<'_>,
    band: &Band,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut reach = Reach::of(band);
    if let Some(c) = circle_in_pieces(l, zone) {
        let f = c.frame();
        band.disc(f.origin(), f.z().into(), c.radius().mm(), &mut reach);
        return Ok(band.holds(&reach, zone));
    }
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let ends = (u.start().point(), u.end().point());
        let over = (curve, *interval);
        if reaches(band, over, ends, zone, &mut reach, budget, cx.stop)?.is_none() {
            return Ok(false);
        }
    }
    Ok(band.holds(&reach, zone))
}

/// Whether the loop `l`, not whole in `band`, has rim edges of both bends ([`beside`]) and the fill of a
/// concave round of `size` is not told to keep off it.
///
/// # Errors
///
/// A spent budget or a stop.
fn reached(
    body: &Brep,
    l: scx_brep::Loop<'_>,
    (band, size, zone): (&Band, f64, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut reach = Reach::of(band);
    for u in l.uses() {
        // a straight use is not paid for in the read of it
        Walk::new(budget, cx.stop).pay(1)?;
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let ends = (u.start().point(), u.end().point());
        let over = (curve, *interval);
        if reaches(band, over, ends, zone, &mut reach, budget, cx.stop)?.is_none() {
            return Ok(false);
        }
    }
    if band.clears(&reach, zone) {
        return Ok(false);
    }
    let mut bends = BTreeSet::new();
    for u in l.uses() {
        match crate::plan::character(body, u.edge().id(), size, budget, cx.stop)
            .map_err(InsertError::Plan)?
        {
            Character::Sharp(bend) => bends.insert(bend == Bend::Convex),
            Character::Smooth => return Ok(false),
        };
        if bends.len() > 1 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The footprint loop `l`, of a support of normal `normal`, as segments in `frame` (on the
/// support, x along the band's edge, z along `normal`), where it lies in the support's plane and
/// every use is a line, a circle, an ellipse (exact, or a Boolean's rational quadratic NURBS,
/// [`elliptic_spans`]) or a polynomial NURBS of degree 3 or less (its Bezier spans,
/// [`scx_local::nurbs_spans`]); `None` for any other (a cut, and a boss carried on along its own
/// sides, need none). A whole ellipse is two arcs (a [`Segment::Ellipse`] stands for an arc),
/// split at its parameter's middle.
fn footprint(
    l: scx_brep::Loop<'_>,
    frame: &Frame,
    normal: Vec3,
    zone: f64,
) -> Option<Vec<Segment>> {
    let at = frame.origin();
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |p: Point3| Point2::new((p - at).dot(x), (p - at).dot(y));
    let mut segs = Vec::new();
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (p, q) = (u.start().point(), u.end().point());
        match curve {
            Curve::Line(_) => {
                segs.push(Segment::line(local(p), local(q)));
            }
            Curve::Circle(c) => {
                if Vec3::from(c.frame().z()).cross(normal).length() > zone / c.radius().mm() {
                    return None;
                }
                let centre = c.frame().origin();
                if (centre - at).dot(normal).abs() > zone {
                    return None;
                }
                let r = c.radius().mm();
                if (p - q).length() <= zone {
                    // the whole circle starts at the edge's vertex (PF1373)
                    segs.push(Segment::circle_seamed_at(
                        local(centre),
                        r,
                        local(p),
                        Sense::Forward,
                    )?);
                } else {
                    let (a, b, m) = (local(p), local(q), local(curve.point(interval.mid())));
                    let (ab, am) = (b - a, m - a);
                    let sense = if ab.x * am.y - ab.y * am.x < 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    segs.push(Segment::arc(local(centre), a, b, sense));
                }
            }
            Curve::Ellipse(el) => {
                let f = el.frame();
                let ex: Vec3 = f.x().into();
                let (a, b) = (el.semi_x().mm(), el.semi_y().mm());
                if Vec3::from(f.z()).cross(normal).length() > zone / a.max(b) {
                    return None;
                }
                let centre = f.origin();
                if (centre - at).dot(normal).abs() > zone {
                    return None;
                }
                let major = local(centre + ex * a) - local(centre);
                let arc = |s: Point2, e: Point2, m: Point2| {
                    // the arc from s to e through m runs counter-clockwise where m lies to the
                    // right of the chord s -> e (an ellipse is convex)
                    let (se, sm) = (e - s, m - s);
                    let sense = if se.x * sm.y - se.y * sm.x < 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    Segment::Ellipse {
                        centre: local(centre),
                        major,
                        ratio: b / a,
                        start: s,
                        end: e,
                        sense,
                    }
                };
                let along = |k: f64| {
                    local(curve.point(interval.min() + k * (interval.max() - interval.min())))
                };
                if (p - q).length() <= zone {
                    let (s, m) = (local(p), along(0.5));
                    segs.push(arc(s, m, along(0.25)));
                    segs.push(arc(m, s, along(0.75)));
                } else {
                    segs.push(arc(local(p), local(q), along(0.5)));
                }
            }
            Curve::Nurbs(n) => {
                let pts: Vec<Point3> = n
                    .points()
                    .iter()
                    .map(|c| Point3::new(c[0], c[1], c[2]))
                    .collect();
                if pts.iter().any(|&c| (c - at).dot(normal).abs() > zone) {
                    return None;
                }
                let spans = if n.is_rational() {
                    // the use runs along the curve or against it
                    let (&first, &last) = (pts.first()?, pts.last()?);
                    let along = (p - first).length() <= (p - last).length();
                    elliptic_spans(n, interval, &local).map(|spans| {
                        if along {
                            spans
                        } else {
                            spans.into_iter().rev().map(reversed_ellipse).collect()
                        }
                    })
                } else {
                    // a polynomial NURBS: its Bezier spans, in the use's sense
                    scx_local::nurbs_spans(n, *interval, u.sense(), frame)
                };
                segs.extend(spans?);
            }
            _ => return None,
        }
    }
    Some(segs)
}

/// The rational quadratic NURBS `n` (a Boolean's ellipse) over its whole domain `interval`, in
/// Bezier form (every inner knot doubled), as one [`Segment::Ellipse`] arc a span in the plane
/// coordinates `local`; `None` for another curve, or a span that is not an ellipse's arc.
///
/// A span `P0, P1, P2` of weights `w0, w1, w2` is the conic of shape `w = w1 / sqrt(w0 w2)`,
/// an ellipse's arc for `w < 1`. With `M` the chord's middle, its centre is
/// `C = M + (M - P1) w² / (1 - w²)`, its shoulder `S = (M + w P1) / (1 + w)` lies on it with
/// the tangent there along the chord, so `u = S - C` and a `v` along the chord are conjugate
/// semi-diameters, `v`'s length set by `P0` on the ellipse; the axes are the eigenvectors of
/// `u uᵀ + v vᵀ`, the semi-axes the roots of its eigenvalues.
fn elliptic_spans(
    n: &scx_nurbs::NurbsCurve<3>,
    interval: &Extent1d,
    local: &impl Fn(Point3) -> Point2,
) -> Option<Vec<Segment>> {
    let (dom, w) = (n.domain(), n.weights()?);
    let len = dom.max() - dom.min();
    if n.degree() != 2
        || (interval.min() - dom.min()).abs() > 1e-12 * len.max(1.0)
        || (interval.max() - dom.max()).abs() > 1e-12 * len.max(1.0)
    {
        return None;
    }
    let pts = n.points();
    let k = n.knots();
    let count = (pts.len() - 1) / 2;
    if pts.len() != 2 * count + 1 || k.len() != pts.len() + 3 {
        return None;
    }
    // Bezier form: 0 0 0, each inner knot twice, then 1 1 1
    for i in 0..count.saturating_sub(1) {
        if k.get(3 + 2 * i)? != k.get(4 + 2 * i)? {
            return None;
        }
    }
    let pt = |i: usize| pts.get(i).map(|c| local(Point3::new(c[0], c[1], c[2])));
    let mut out = Vec::with_capacity(count);
    for j in 0..count {
        let (a, m, b) = (pt(2 * j)?, pt(2 * j + 1)?, pt(2 * j + 2)?);
        let (w0, w1, w2) = (*w.get(2 * j)?, *w.get(2 * j + 1)?, *w.get(2 * j + 2)?);
        if [w0, w1, w2].iter().any(|x| x.is_nan() || *x <= 0.0) {
            return None;
        }
        let shape = w1 / (w0 * w2).sqrt();
        if shape.is_nan() || shape >= 1.0 - 1e-9 {
            return None;
        }
        let mid = a + (b - a) * 0.5;
        let c = mid + (mid - m) * (shape * shape / (1.0 - shape * shape));
        let s = mid + (m - mid) * (shape / (1.0 + shape));
        let u = s - c;
        let chord = b - a;
        let cl = chord.length();
        if cl <= 0.0 {
            return None;
        }
        let vh = chord * (1.0 / cl);
        // a - c = alpha u + beta vh
        let r = a - c;
        let det = u.x * vh.y - u.y * vh.x;
        if det.abs() <= f64::EPSILON * u.length() {
            return None;
        }
        let alpha = (r.x * vh.y - r.y * vh.x) / det;
        let beta = (u.x * r.y - u.y * r.x) / det;
        let rest = 1.0 - alpha * alpha;
        if rest.is_nan() || rest <= 0.0 {
            return None;
        }
        let v = vh * (beta.abs() / rest.sqrt());
        let (major, minor) = principal_axes(u, v)?;
        // the arc from a to b through s runs counter-clockwise where s lies right of a -> b
        let sm = s - a;
        let sense = if chord.x * sm.y - chord.y * sm.x < 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        out.push(Segment::Ellipse {
            centre: c,
            major,
            ratio: minor / major.length(),
            start: a,
            end: b,
            sense,
        });
    }
    Some(out)
}

/// An ellipse arc run the other way.
fn reversed_ellipse(s: Segment) -> Segment {
    match s {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::Ellipse {
            centre,
            major,
            ratio,
            start: end,
            end: start,
            sense: sense.reversed(),
        },
        other => other,
    }
}

/// A footprint on a plane: its support's normal, its frame and its segments where every
/// edge is one ([`footprint`]).
type Planar = (Vec3, Frame, Option<Vec<Segment>>);

/// The faces reached from `walls` across every edge but those of `rims`, and whether they come to an asked
/// edge or to `support`: they are not all told then. `None` where a face is not the body's.
///
/// # Errors
///
/// A spent budget and a stop.
fn flooded(
    body: &Brep,
    (support, walls, rims): (FaceId, &BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    asked: &BTreeSet<scx_brep::EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<(BTreeSet<FaceId>, bool)>, InsertError> {
    let mut faces = walls.clone();
    let mut front: Vec<FaceId> = walls.iter().copied().collect();
    while let Some(f) = front.pop() {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if asked.contains(&e.id()) {
                return Ok(Some((faces, true)));
            }
            for fin in e.fins() {
                walk.step()?;
                if fin.face == support {
                    return Ok(Some((faces, true)));
                }
                if faces.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    Ok(Some((faces, false)))
}

/// The feature whose footprint is loop `at` of `support`, of rim edges `rim`: its faces, cut
/// off from the rest of the body by the rim, and a boss's column; `None` where the rim is not
/// all of one bend, the faces reach the support or an asked edge, a boss stands on a curved
/// support (`planar` is `None`), or a boss leaving its column reaches below its support's
/// plane (module docs). In a `concave` round's band a cut whose faces reach the support or
/// an asked edge runs on through the body: it is kept as [`Through`] on a plane with a footprint
/// of segments (PF2614, PF7800), else `None` as before. With `own` a boss's leaning sides go on along their
/// own surfaces ([`Slopes`], row PF6778). `hole` says that the loop is proved an inner one. `under` is the
/// asked edge and its band the loop was found in, for a loop of both bends ([`beside`]): with none such
/// a loop is no feature. `bare` reads a boss without its bores, which another feature has: those that run on
/// under its support say nothing of its sides.
#[allow(clippy::too_many_arguments)]
fn feature(
    body: &Brep,
    support: FaceId,
    (at, rim, hole): (usize, &[scx_brep::EdgeId], bool),
    under: Option<(scx_brep::EdgeId, &Band, &[BlendAsk])>,
    asked: &BTreeSet<scx_brep::EdgeId>,
    (planar, footbox): (Option<Planar>, Extent3d),
    (size, concave, own, bare): (f64, bool, bool, bool),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let asks = under.map_or(&[][..], |(_, _, asks)| asks);
    let mut bends = BTreeSet::new();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    // those that rise from the support, across a concave edge
    let mut risers: BTreeSet<FaceId> = BTreeSet::new();
    for &e in rim {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let fins: Vec<_> = edge.fins().collect();
        let &[a, b] = fins.as_slice() else {
            return Ok(None);
        };
        let wall = if a.face == support { b.face } else { a.face };
        if wall == support {
            return Ok(None);
        }
        walls.insert(wall);
        match crate::plan::character(body, e, size, budget, cx.stop).map_err(InsertError::Plan)? {
            Character::Sharp(bend) => {
                bends.insert(bend == Bend::Convex);
                if bend == Bend::Concave {
                    risers.insert(wall);
                }
            }
            Character::Smooth => return Ok(None),
        }
    }
    let [convex] = bends.into_iter().collect::<Vec<_>>()[..] else {
        let Some(under) = under.filter(|_| concave && hole && planar.is_some()) else {
            return Ok(None);
        };
        let read = &mut Walk::new(budget, cx.stop);
        let under = (under.0, under.1);
        let mouth = mouth(body, (support, at), &risers, under, read)?;
        let kept = beside(
            body,
            (support, mouth, (under.1.frame_at().1, size)),
            (&walls, &risers, rim),
            asked,
            budget,
            cx,
        )?;
        // the insert would be wrong there
        return match (kept, mouth) {
            (None, Mouth::Under(edge)) => Err(InsertError::Kept {
                face: support,
                cause: KeepError::SealedCut {
                    edge,
                    cut: walls.difference(&risers).copied().collect(),
                },
            }),
            (kept, _) => Ok(kept),
        };
    };
    let boss = !convex;
    // the faces the rim cuts off: across every edge but the rim's
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let cut = (support, &walls, &rims);
    let Some((mut faces, leaks)) = flooded(body, cut, asked, &mut Walk::new(budget, cx.stop))?
    else {
        return Ok(None);
    };
    if leaks && boss && !concave && !bare {
        return Ok(None);
    }
    if leaks && !boss {
        // a through cut; in a concave round's band its walls are continued along the support's
        // normal
        let told = to_other_mouths(
            body,
            support,
            (&walls, &rims),
            asked,
            &mut Walk::new(budget, cx.stop),
        )?;
        // under a convex round the cut's void, from mouth to mouth, is taken from the round
        // (row PF8643, the pin's round sectioned by a cut's walls, through or blind); one whose
        // other mouths are not told takes the blend as it is
        if !concave {
            return Ok(told.map(|faces| Feature {
                support,
                faces: faces.into_iter().collect(),
                column: None,
                through: None,
                bores: Vec::new(),
                mouths: Vec::new(),
                open: true,
                beside: None,
                leans: false,
            }));
        }
        let Some((normal, frame, Some(segs))) = planar else {
            return Ok(None);
        };
        let faces = told.unwrap_or_else(|| walls.clone());
        let cut = (support, &faces, &walls, &rims);
        let through = through(
            body,
            cut,
            (normal, frame, segs),
            (footbox, false, size),
            (asked, asks),
            budget,
            cx,
        )?;
        return Ok(Some(Feature {
            support,
            faces: faces.into_iter().collect(),
            column: None,
            through: Some(through),
            bores: Vec::new(),
            mouths: Vec::new(),
            open: true,
            beside: None,
            leans: false,
        }));
    }
    if !boss {
        // under a concave round's fill the cut goes on straight up from its mouth
        let through = match planar {
            Some((normal, frame, Some(segs))) if concave => {
                let cut = (support, &faces, &walls, &rims);
                let on = (normal, frame, segs);
                Some(through(
                    body,
                    cut,
                    on,
                    (footbox, true, size),
                    (asked, asks),
                    budget,
                    cx,
                )?)
            }
            _ => None,
        };
        return Ok(Some(Feature {
            support,
            faces: faces.into_iter().collect(),
            column: None,
            through,
            bores: Vec::new(),
            mouths: Vec::new(),
            open: false,
            beside: None,
            leans: false,
        }));
    }
    // a boss a bore runs through leaks by it: its faces end at the bore's far mouth
    if leaks {
        let Some(own) = to_other_mouths(
            body,
            support,
            (&walls, &rims),
            asked,
            &mut Walk::new(budget, cx.stop),
        )?
        else {
            return Ok(None);
        };
        faces = own;
    }
    let mut bores = if concave || bare {
        bores(
            body,
            support,
            (&walls, &mut faces),
            (size, asked),
            budget,
            cx,
        )?
    } else {
        Vec::new()
    };
    if leaks && !cut_off(body, support, &faces, &bores) {
        return Ok(None);
    }
    if bare {
        bores.clear();
    }
    let mouths = if concave {
        other_mouths(body, (support, &walls, &faces), size, budget, cx)?
    } else {
        Vec::new()
    };
    let faces: Vec<FaceId> = faces.into_iter().collect();
    // a boss: only on a plane, its walls continued along the plane's normal (module docs)
    let Some((normal, frame, segs)) = planar else {
        return Ok(None);
    };
    // under a concave blend it is put back as it stands. A bore of its own that leaves it by another face of the
    // body, or by the support, does not let it
    let all: BTreeSet<FaceId> = (faces.iter().copied())
        .chain(bores.iter().flat_map(|b| b.faces.iter().copied()))
        .collect();
    let alone = if concave && !leaks && hole {
        alone::of(
            body,
            (support, at),
            all.clone(),
            &mut Walk::new(budget, cx.stop),
        )?
    } else {
        None
    };
    // where promotion is off a net takes no column of planes and cylinders, and a bore in it is not
    // read: a fill over the bore would close it
    if concave && !cx.promotes() {
        let net =
            |f: &FaceId| (body.face(*f)).is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let bored =
            |f: &FaceId| !walls.contains(f) && body.face(*f).is_some_and(|f| f.loops().count() > 1);
        if net(&support) && alone.is_none()
            || all.iter().any(|f| bored(f) && (net(&support) || net(f)))
        {
            return Ok(None);
        }
    }
    // its column is made of segments; sides carried on are not
    if segs.is_none() && !own && alone.is_none() {
        return Ok(None);
    }
    // towards it from the support
    let o = frame.origin();
    let side = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.start().point()).collect::<Vec<_>>())
        .map(|p| (p - o).dot(normal))
        .find(|h| h.abs() > zone);
    let Some(side) = side else {
        return Ok(None);
    };
    let up = if side > 0.0 { normal } else { -normal };
    let Some(frame) = Frame::new(o, up, frame.x().into()) else {
        return Ok(None);
    };
    if alone.is_some() {
        return Ok(Some(Feature {
            support,
            faces,
            column: Some(Column {
                frame,
                segs: Vec::new(),
                footbox,
                walls: walls.into_iter().collect(),
                over: None,
                slopes: None,
                alone,
                adds: concave,
            }),
            through: None,
            bores,
            mouths,
            open: false,
            beside: None,
            leans: false,
        }));
    }
    // the most a wall runs, up to the boss's top or down to the body's far side: what leans by
    // more than the zone over it is no upright wall
    let Some(whole) = body.bounding_box() else {
        return Ok(None);
    };
    let reach = whole
        .corners()
        .into_iter()
        .map(|c| (c - o).dot(up).abs())
        .fold(footbox.max_length(), f64::max);
    let tilt = zone / reach.max(zone);
    let aslant = own
        && (!walls.iter().all(|&w| upright(body, w, up, tilt))
            || corners_lean(body, &rims, up, tilt));
    let leaning = aslant || (own && segs.is_none());
    let within = faces
        .iter()
        .all(|&f| inside_column(body, f, &walls, up, &frame, reach, zone));
    if !within {
        // a boss leaving its column is kept whole where its faces lie on its side of the
        // support's plane (the prism over the support then holds it, and nothing of the body
        // below the plane is read from it)
        match stands_above(body, &faces, &rims, &frame, budget, cx)? {
            Above::Yes => {}
            // asked to stop on it, a blend must not cut under a boss that is merely not read
            Above::Untold if own => {
                return Err(InsertError::Kept {
                    face: support,
                    cause: KeepError::SidesNotTold {
                        support,
                        sides: walls.into_iter().collect(),
                    },
                });
            }
            Above::Untold | Above::No => return Ok(None),
        }
    }
    let over = if within || leaning {
        None
    } else {
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let mut rect = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for &f in &faces {
            let Some(b) = body.face(f).and_then(scx_brep::Face::bounding_box) else {
                return Ok(None);
            };
            for c in b.corners() {
                let w = c - o;
                let (px, py) = (w.dot(x), w.dot(y));
                rect = [
                    rect[0].min(px),
                    rect[1].min(py),
                    rect[2].max(px),
                    rect[3].max(py),
                ];
            }
        }
        let grow = (rect[2] - rect[0]).max(rect[3] - rect[1]);
        if !grow.is_finite() || grow <= zone {
            return Ok(None);
        }
        Some([
            rect[0] - grow,
            rect[1] - grow,
            rect[2] + grow,
            rect[3] + grow,
        ])
    };
    // the footprint seen from the boss side: x kept, y turned with z
    let segs = segs.unwrap_or_default();
    let segs = if side > 0.0 {
        segs
    } else {
        segs.into_iter().map(mirror_y).collect()
    };
    let slopes = leaning.then(|| Slopes {
        meet: sides_meet(body, &walls, &rims, &frame),
        walls: walls.iter().copied().collect(),
        rim: rim.to_vec(),
        aslant,
    });
    Ok(Some(Feature {
        support,
        faces,
        column: Some(Column {
            frame,
            segs,
            footbox,
            walls: walls.into_iter().collect(),
            over,
            slopes,
            alone: None,
            adds: concave,
        }),
        through: None,
        bores,
        mouths,
        open: false,
        beside: None,
        leans: false,
    }))
}

/// How many pieces an edge of a mouth is read in under a law's fill ([`mouth`]), whose width is
/// taken at its greatest over each.
const LAW_PIECES: u32 = 32;

/// Whether the fill of the round of `edge`, of `band`, may go over the open mouth in loop `at` of `support`,
/// the rim of a cut with a boss across its mouth whose walls at the foot are `risers`. What is not read may.
///
/// # Errors
///
/// A spent budget or a stop.
fn mouth(
    body: &Brep,
    (support, at): (FaceId, usize),
    risers: &BTreeSet<FaceId>,
    (edge, band): (scx_brep::EdgeId, &Band),
    walk: &mut Walk<'_>,
) -> Result<Mouth, InsertError> {
    let zone = body.resolution().zone().mm();
    let under = Ok(Mouth::Under(edge));
    walk.steps(at)?;
    let Some(l) = body.face(support).and_then(|f| f.loops().nth(at)) else {
        return under;
    };
    let pieces = match band {
        Band::Slabs {
            across: Across::Law(_),
            ..
        } => LAW_PIECES,
        _ => 1,
    };
    for u in l.uses() {
        let mut rises = false;
        for f in u.edge().fins() {
            walk.step()?;
            rises |= risers.contains(&f.face);
        }
        if rises {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return under;
        };
        let cut = |k: u32| interval.min() + interval.length() * f64::from(k) / f64::from(pieces);
        for k in 0..pieces {
            // a straight one is not paid for in the read of it
            walk.pay(1)?;
            let (over, ends) = if pieces == 1 {
                (*interval, (u.start().point(), u.end().point()))
            } else {
                let (a, b) = (cut(k), cut(k + 1));
                let Some(over) = Extent1d::new(a, b) else {
                    return under;
                };
                (over, (curve.point(a), curve.point(b)))
            };
            let mut reach = Reach::of(band);
            let (budget, stop) = (&mut *walk.budget, walk.stop);
            let read = reaches(band, (curve, over), ends, zone, &mut reach, budget, stop)?;
            if read.is_none() || !band.clears(&reach, zone) {
                return under;
            }
        }
    }
    Ok(Mouth::Clear)
}

/// How high the `fills` of `made` stand over the plane through `o` square to `up`: read on their edges, as a
/// concave round only rises from the one support to the other. `None` where an edge is not read, or there
/// is none.
///
/// # Errors
///
/// A spent budget or a stop.
fn height_of(
    made: &Brep,
    fills: &[FaceId],
    (o, up): (Point3, Vec3),
    walk: &mut Walk<'_>,
) -> Result<Option<f64>, InsertError> {
    let Some(x) = up.normalized().map(|u| Vec3::from(u.any_perp())) else {
        return Ok(None);
    };
    let along = Band::Slabs {
        at: o,
        x,
        slabs: vec![(up, [0.0, f64::INFINITY])],
        across: Across::Whole,
    };
    let zone = made.resolution().zone().mm();
    let mut reach = Reach::of(&along);
    for &f in fills {
        let Some(face) = made.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            walk.pay(1)?;
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let ends = (u.start().point(), u.end().point());
            let (over, budget, stop) = ((curve, *interval), &mut *walk.budget, walk.stop);
            if reaches(&along, over, ends, zone, &mut reach, budget, stop)?.is_none() {
                return Ok(None);
            }
        }
    }
    Ok((reach.0.first()).and_then(|r| r[1].is_finite().then_some(r[1])))
}

/// Pays for the range of `face` along a line: its uses, their stored poles and its net's, each before it is
/// read.
///
/// # Errors
///
/// A spent budget and a stop.
fn pay_range(face: scx_brep::Face<'_>, walk: &mut Walk<'_>) -> Result<(), InsertError> {
    walk.steps(match face.surface() {
        Surface::Nurbs(n) => n.points().points().len(),
        Surface::Procedural(p) => p.net().points().points().len(),
        _ => 0,
    })?;
    for u in face.uses() {
        walk.step()?;
        walk.steps(stored(u.record()))?;
    }
    Ok(())
}

/// The range of `face` along `d`, told from the plane through `o` square to it. `None` where it is not read.
fn range_from(face: scx_brep::Face<'_>, d: Vec3, o: Point3) -> Option<Ivl> {
    let range = scx_bodyq::face_range_along(face, d).ok()?;
    let round = scx_bodyq::round_range_along(face, d);
    let range = round.map_or(range, |r| Ivl::new(range.lo.max(r.lo), range.hi.min(r.hi)));
    Some(range - Ivl::from(o.to_vec().dot(d)))
}

/// What [`stands_over`] finds.
struct Overhead {
    /// The top of the faces it is over.
    top: f64,
    /// How high each face begins, and whether it is a flat one that looks up.
    found: Vec<(f64, bool)>,
}

/// What stands above the plane of `support`, by more than half a zone, over the faces `under`, seen along `x` and across it, one
/// of them too, and is none of `but`. `None` where a place is not read.
///
/// # Errors
///
/// A spent budget and a stop.
fn stands_over(
    body: &Brep,
    support: FaceId,
    [x, up]: [Vec3; 2],
    (under, but): (&BTreeSet<FaceId>, &BTreeSet<FaceId>),
    walk: &mut Walk<'_>,
) -> Result<Option<Overhead>, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some(o) = (body.face(support)).and_then(|s| s.uses().map(|u| u.start().point()).next())
    else {
        return Ok(None);
    };
    let along = [x, up.cross(x), up];
    let of = |f: scx_brep::Face<'_>, d: Vec3| range_from(f, d, o);
    let mut held: Option<[Ivl; 3]> = None;
    for &f in under {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        pay_range(face, walk)?;
        let [Some(a), Some(b), Some(c)] = along.map(|d| of(face, d)) else {
            return Ok(None);
        };
        held = Some(held.map_or([a, b, c], |h| [h[0].hull(a), h[1].hull(b), h[2].hull(c)]));
    }
    let Some([along_x, across, high]) = held else {
        return Ok(None);
    };
    let top = high.hi;
    let mut found = Vec::new();
    for face in body.faces_by(|n| walk.pay(n as u64))? {
        if face.id() == support || but.contains(&face.id()) {
            continue;
        }
        pay_range(face, walk)?;
        let Some(high) = of(face, up) else {
            return Ok(None);
        };
        let over =
            |d: Vec3, held: Ivl| of(face, d).is_none_or(|r| r.lo <= held.hi && r.hi >= held.lo);
        if high.lo > zone / 2.0 && over(along[0], along_x) && over(along[1], across) {
            let looks_up = crate::runout::outward(body, face.id()).is_some_and(|n| n.dot(up) > 0.0);
            found.push((high.lo, looks_up));
        }
    }
    Ok(Some(Overhead { top, found }))
}

/// Whether [`open_beside`] has no room at the cut's `faces` and the `boss`: something else of `body` hangs over
/// them, above the `support` and lower than the boss's top or the blend's `size` or nearer above those than it
/// needs, or a flat end of the boss is too low to step under. What is not read hangs there.
///
/// # Errors
///
/// A spent budget and a stop.
fn no_room(
    body: &Brep,
    (support, size): (FaceId, f64),
    on: [Vec3; 2],
    (faces, boss): (&BTreeSet<FaceId>, &BTreeSet<FaceId>),
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    walk.steps(faces.len() + boss.len())?;
    let pair = faces | boss;
    let read = stands_over(body, support, on, (&pair, &pair), walk)?;
    let least = LEAST_STEP * body.resolution().zone().mm();
    let Some(read) = read else {
        return Ok(true);
    };
    let to = read.top.max(size);
    if (read.found.iter()).any(|&(low, _)| low < to || (low - to) / 2.0 < least) {
        return Ok(true);
    }
    // the cut's faces hold the boss's too
    let own = stands_over(body, support, on, (boss, &BTreeSet::new()), walk)?;
    Ok(own.is_none_or(|r| r.found.iter().any(|&(low, _)| low / 2.0 < least)))
}

/// Where a bore of a boss across a cut's mouth ends ([`bore_ends`]).
enum BoreEnds {
    /// In the boss or the part under it: it has one mouth, in a flat end of the boss.
    Blind,
    /// Over the cut's mouth, which goes up through it.
    OverMouth,
}

/// Where the `bore` of a `boss` across the mouth of a cut with the walls `cut` in `support` ends, `up` being
/// the way out of that. `None` for one that is neither of [`BoreEnds`] and so would be closed by the fill or
/// opened another way than it runs: one that comes out under an arm of the boss or into the cut's wall, that has
/// two mouths in one end, that is a pocket in an underside, or whose walls lean at its mouth.
///
/// # Errors
///
/// A spent budget and a stop.
fn bore_ends(
    body: &Brep,
    (support, up): (FaceId, Vec3),
    (bore, boss, cut): (&Feature, &BTreeSet<FaceId>, &BTreeSet<FaceId>),
    walk: &mut Walk<'_>,
) -> Result<Option<BoreEnds>, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some(o) = (body.face(support)).and_then(|s| s.uses().map(|u| u.start().point()).next())
    else {
        return Ok(None);
    };
    walk.steps(bore.faces.len())?;
    let own: BTreeSet<FaceId> = bore.faces.iter().copied().collect();
    let mut ends = BTreeSet::new();
    let mut upright = true;
    for g in own.iter().filter_map(|&f| body.face(f)) {
        let along = runs_along(g.surface(), up, SQUARE);
        upright &= along;
        for u in g.uses() {
            for fin in u.edge().fins() {
                walk.step()?;
                if own.contains(&fin.face) {
                    continue;
                }
                if !along || !boss.contains(&fin.face) {
                    return Ok(None);
                }
                ends.insert(fin.face);
            }
        }
    }
    let mut down = 0;
    for g in ends.iter().filter_map(|&f| body.face(f)) {
        let (mut mouths, mut over) = (0, false);
        for l in g.loops() {
            let mut of_bore = false;
            for fin in l.uses().flat_map(|u| u.edge().fins().collect::<Vec<_>>()) {
                walk.step()?;
                of_bore |= own.contains(&fin.face);
                over |= cut.contains(&fin.face);
            }
            mouths += usize::from(of_bore);
        }
        let (Surface::Plane(p), Some(out)) = (g.surface(), crate::runout::outward(body, g.id()))
        else {
            return Ok(None);
        };
        // level with the support and with the cut's wall at its rim, it lies over the cut's mouth
        let level = (p.frame().origin() - o).dot(up).abs() <= zone;
        let looks_down = out.dot(up) < 0.0;
        if mouths != 1 || looks_down && !(level && over) {
            return Ok(None);
        }
        down += usize::from(looks_down);
    }
    Ok(match (ends.len(), down) {
        (1, 0) => Some(BoreEnds::Blind),
        (2.., 1) if upright => Some(BoreEnds::OverMouth),
        _ => None,
    })
}

/// A cut with a boss across its mouth, whose rim is the loop `rim` of the plane face `support`: the
/// boss's foot where it bends one way, the cut's mouth where it bends the other (scx issue 2834).
/// Under a concave round's fill the boss stands as it is, and the cut is
/// open where the boss leaves its mouth open, its walls and the boss's continued through the fill
/// ([`open_beside`]). The boss closes the rest of the mouth, so the fill lies on it there.
///
/// `None` where the faces the rim cuts off are not told, or the boss is not all of walls between flat ends: the
/// fill would stop at a bore through its side. A bore down from a flat end is a cut of its own, open through
/// the fill ([`bores`]). Beside a boss with a wall that leans the cut goes up in one step, and is
/// refused where the fill lies on the boss's top over the mouth. Where the fill keeps off the mouth such a
/// boss is `None` too: the blend goes round it by itself. So is one that leans and runs on into the part.
///
/// # Errors
///
/// A spent budget and a stop.
fn beside(
    body: &Brep,
    (support, mouth, (x, size)): (FaceId, Mouth, (Vec3, f64)),
    (walls, risers, rim): (&BTreeSet<FaceId>, &BTreeSet<FaceId>, &[scx_brep::EdgeId]),
    asked: &BTreeSet<scx_brep::EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let Some(up) = crate::runout::outward(body, support) else {
        return Ok(None);
    };
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let mut walk = Walk::new(budget, cx.stop);
    // the boss's faces, up to the walls of the cut
    let mut boss = risers.clone();
    let mut front: Vec<FaceId> = risers.iter().copied().collect();
    // whether it runs on into the rest of the body, by an arm to the wall or a bore out through the part
    let mut runs_on = false;
    while let Some(f) = front.pop() {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            walk.step()?;
            if rims.contains(&u.edge().id()) {
                continue;
            }
            runs_on |= asked.contains(&u.edge().id());
            for fin in u.edge().fins() {
                walk.step()?;
                if fin.face != support && !walls.contains(&fin.face) && boss.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    walk.steps(walls.len())?;
    let cut: BTreeSet<FaceId> = walls.difference(risers).copied().collect();
    let zone = body.resolution().zone().mm();
    let o = (body.face(support)).and_then(|s| s.uses().map(|u| u.start().point()).next());
    let Some(o) = o else {
        return Ok(None);
    };
    let (found, over) = if runs_on {
        // no bore of it is a cut of its own then, and only what of it stands over the support has holes to watch
        let of = (support, (o, up), zone);
        let over = standing_on(body, of, (risers, &cut, &rims), (asked, false), &mut walk)?;
        (Vec::new(), over)
    } else {
        // the bores down from its flat ends go up through the fill as cuts of their own
        let own = (size, asked);
        (
            bores(body, support, (risers, &mut boss), own, budget, cx)?,
            None,
        )
    };
    // a pocket in its side is opened by nothing: the fill is to keep out of it
    let watched = over.as_ref().unwrap_or(&boss);
    let mouths = other_mouths(body, (support, risers, watched), size, budget, cx)?;
    let mut walk = Walk::new(budget, cx.stop);
    let mut bores = Vec::new();
    let mut rims_of_bores = BTreeSet::new();
    for bore in found {
        walk.steps(bore.faces.len())?;
        for g in bore.faces.iter().filter_map(|&f| body.face(f)) {
            for u in g.uses() {
                walk.step()?;
                rims_of_bores.insert(u.edge().id());
            }
        }
        match bore_ends(body, (support, up), (&bore, &boss, &cut), &mut walk)? {
            Some(BoreEnds::Blind) => bores.push(bore),
            // the cut beside the boss goes up through it too
            Some(BoreEnds::OverMouth) => boss.extend(bore.faces),
            None => return Ok(None),
        }
    }
    // upright walls, one that stands over the mouth alone among them, or a plane's, a cylinder's or a cone's that lean, and
    // flat ends, with no other hole
    let mut leans = false;
    for &f in &boss {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        let mut open = 0;
        for (l, record) in face.loops().zip(&face.record().loops) {
            walk.steps(1 + record.uses.len())?;
            open += usize::from(!l.uses().any(|u| rims_of_bores.contains(&u.edge().id())));
        }
        let flat = !risers.contains(&f)
            && matches!(face.surface(), Surface::Plane(p)
            if Vec3::from(p.frame().z()).cross(up).length() <= SQUARE);
        if flat {
            if open != 1 {
                return Ok(None);
            }
        } else if !runs_along(face.surface(), up, SQUARE) {
            let fits = match face.surface() {
                Surface::Cone(_) | Surface::Plane(_) => true,
                // not one that lies over the mouth
                Surface::Cylinder(c) => Vec3::from(c.frame().z()).dot(up).abs() > 0.5,
                _ => false,
            };
            if !fits {
                return Ok(None);
            }
            leans = true;
        }
    }
    // where the fill keeps off the mouth the blend goes round it by itself, and one that leans and runs on into the
    // rest of the body is not told
    if leans && (runs_on || mouth == Mouth::Clear) {
        return Ok(None);
    }
    let Some((faces, leaks)) = flooded(body, (support, walls, &rims), asked, &mut walk)? else {
        return Ok(None);
    };
    let faces = if leaks {
        match to_other_mouths(body, support, (walls, &rims), asked, &mut walk)? {
            Some(own) => own,
            None => return Ok(None),
        }
    } else {
        faces
    };
    let mut own = BTreeSet::new();
    for bore in &bores {
        walk.steps(1 + bore.faces.len())?;
        own.extend(bore.faces.iter().copied());
    }
    walk.steps(faces.len())?;
    let faces: BTreeSet<FaceId> = faces.difference(&own).copied().collect();
    // where the fill keeps off the mouth the blend can go round the boss by itself: it does where the boss
    // only touches the mouth, no edge between the two, and where there is no room to open the cut beside it:
    // under what hangs over the pair, which can't be taken off the body there, and over a boss hardly higher
    // than the resolution. The floor of a bore counts as hanging there, so round a bored boss it always does
    let mut touch = true;
    for &f in &boss {
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            walk.step()?;
            touch &= !(u.edge().fins())
                .any(|fin| faces.contains(&fin.face) && !boss.contains(&fin.face));
        }
    }
    if mouth == Mouth::Clear
        && (touch || no_room(body, (support, size), [x, up], (&faces, &boss), &mut walk)?)
    {
        return Ok(None);
    }
    Ok(Some(Feature {
        support,
        faces: faces.into_iter().collect(),
        column: None,
        through: None,
        bores,
        mouths,
        open: leaks,
        beside: Some(mouth),
        leans,
    }))
}

/// The [`Through`] of the cut `faces` with the `walls` at its mouth `rims` on `support`, `blind` or
/// not: along the support's normal, or along the bore's own axis where it crosses the corner
/// ([`across_corner`]). `on` is the support's normal and the mouth's frame and segments.
///
/// # Errors
///
/// [`KeepError::BoreNotCarried`], a spent budget and a stop.
fn through(
    body: &Brep,
    (support, faces, walls, rims): (
        FaceId,
        &BTreeSet<FaceId>,
        &BTreeSet<FaceId>,
        &BTreeSet<scx_brep::EdgeId>,
    ),
    (normal, frame, segs): (Vec3, Frame, Vec<Segment>),
    (footbox, blind, size): (Extent3d, bool, f64),
    (asked, asks): (&BTreeSet<scx_brep::EdgeId>, &[BlendAsk]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Through, InsertError> {
    let zone = body.resolution().zone().mm();
    let crossing = across_corner(
        body,
        support,
        (walls, rims),
        (normal, footbox, size),
        asked,
        budget,
        cx,
    )?;
    let mut hull = scx_num::extent2d::Hull2d::EMPTY;
    for b in segs.iter().filter_map(Segment::bounds) {
        hull.add_extent(b);
    }
    let on =
        |x: f64, y: f64| frame.origin() + Vec3::from(frame.x()) * x + Vec3::from(frame.y()) * y;
    let boxed = hull.finish().map(|b| (b.min(), b.max()));
    let middle = crossing
        .is_none()
        .then_some(boxed)
        .flatten()
        .map(|(a, b)| on(0.5 * (a.x + b.x), 0.5 * (a.y + b.y)));
    let corners = boxed.map(|(a, b)| [on(a.x, a.y), on(b.x, a.y), on(b.x, b.y), on(a.x, b.y)]);
    let ahead = match (&crossing, corners) {
        (None, Some(mouth)) => FillAhead::of(body, support, mouth, asks, budget, cx)?,
        _ => FillAhead::whole(body),
    };
    // more than any prism of this body runs ([`blend_kept`]): from the support past the body's far side
    let run_out = body
        .bounding_box()
        .map_or(f64::INFINITY, |b| 4.0 * b.max_length());
    let run = match &crossing {
        Some(c) => Some((c.run, c.face, true, None)),
        None => own_run(body, walls, normal, &ahead, budget, cx)?.map(
            |OwnLine {
                 run,
                 far,
                 all_along,
             }| (run, support, all_along, Some(far)),
        ),
    };
    // square to the support over all of the prism its own frame reads the mouth as it is
    let leans = |run: Vec3| run.cross(normal).length() * run_out > zone * 1e-3;
    let slants = crossing.is_none() && run.is_some_and(|(run, ..)| leans(run));
    // walls that leave the line behind the mouth, by little, are nearly in the prism's own sides there: it ends at the
    // mouth, and the cut is opened as it is
    let behind = match (run, corners, middle) {
        (Some((run, _, false, _)), Some(corners), Some(middle)) if slants => Some(
            (corners.iter().map(|&c| (c - middle).dot(run).abs())).fold(0.0, f64::max)
                + PAST_MOUTH * zone,
        ),
        _ => None,
    };
    let (up, frame, segs, far) = match run {
        Some((run, other, _, far)) if leans(run) => {
            let turned = along_run(&frame, &segs, run, zone);
            let Some((frame, segs)) = turned else {
                return Err(not_carried(support, other, walls));
            };
            let segs = if slants { whole_circle(segs) } else { segs };
            (run, frame, segs, far)
        }
        _ => (normal, frame, segs, None),
    };
    let far = match far {
        Some(far) => far,
        None => ahead.length(up, &mut Walk::new(budget, cx.stop))?,
    };
    let on = (up, &frame, footbox);
    let inside = steps_inside(body, faces, (walls, rims), on, &segs, budget, cx)?;
    Ok(Through {
        frame,
        segs,
        blind,
        undercut: !inside || behind.is_some(),
        behind,
        square: up.dot(normal).abs(),
        along: Some(up.dot(normal) > 0.0),
        crossing,
        goes: if slants { Goes::Slanting } else { Goes::Up },
        middle,
        far,
        ends_in_other: false,
        base: support,
        opened: None,
    })
}

/// The line a cut with one mouth runs along ([`own_run`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct OwnLine {
    /// Its way, a unit one on the side of the support's normal.
    run: Vec3,
    /// The reach taken for it ([`FillAhead::length`]).
    far: f64,
    /// Whether all walls run along it behind the mouth too, over the body's diagonal or `far` if that is longer.
    all_along: bool,
}

/// The way a cut with one mouth runs, where its `walls` there are told to run along one line: that line, on the
/// side of `normal`, so that it is the same cut whether the round or it is made first (scx issue 4036). `None`
/// for any other, and for one whose line is the normal: it goes straight up from its mouth (row `PF7800`).
///
/// They run along a line if none of them departs from its prism by more than the resolution over an estimated reach
/// from the mouth to the far end of the fill (`ahead`), as in a file with rounded coordinates. For a support not read,
/// and a chamfer by distance and angle whose section is not read, that is 1,000 body diagonals ([`NO_BOUND`]), so a
/// small taper can send the cut straight up even where it would stay within the resolution over the fill itself. Every line that some of the walls give, and the
/// normal, is tried, and the one with the smallest greatest departure is taken; of those alike the nearest to the
/// normal. So neither the order of the faces nor the corner a cutter was drawn from counts.
///
/// perf: scx issue 4036: a certificate for each net at the mouth, and for `n` walls the lines of all pairs, each
/// against the walls until one departs too far: up to `n³ / 2` comparisons for a straight hole.
///
/// # Errors
///
/// A spent budget and a stop.
fn own_run(
    body: &Brep,
    walls: &BTreeSet<FaceId>,
    normal: Vec3,
    ahead: &FillAhead,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<OwnLine>, InsertError> {
    let mut walk = Walk::new(budget, cx.stop);
    for &w in walls {
        walk.step()?;
        if let Some(face) = body.face(w) {
            pay_range(face, &mut walk)?;
        }
    }
    let near = read_walls(body, walls, budget, cx)?;
    if near.len() != walls.len() {
        return Ok(None);
    }
    let surfaces = near.iter().map(|(_, s)| s);
    let zone = body.resolution().zone().mm();
    line_of(
        surfaces,
        normal,
        ahead,
        zone,
        &mut Walk::new(budget, cx.stop),
    )
}

/// What a wall at a mouth says of the lines along it.
enum Ways {
    /// A plane's normal.
    Across(Vec3),
    /// A cylinder's axis.
    Axis(Vec3),
    /// The ways of a swept net's rulings.
    Rulings(Vec<Vec3>),
}

impl Ways {
    /// Those of `s`; `None` for a surface that is no plane, cylinder or swept net.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn of(s: &Surface, walk: &mut Walk<'_>) -> Result<Option<Self>, InsertError> {
        walk.step()?;
        Ok(match s {
            Surface::Plane(p) => Some(Self::Across(p.frame().z().into())),
            Surface::Cylinder(c) => Some(Self::Axis(c.frame().z().into())),
            Surface::Nurbs(n) => {
                walk.steps(n.points().points().len())?;
                let mut ways = Vec::new();
                let swept = swept_along(n, |d| {
                    ways.push(d);
                    true
                });
                swept.then_some(Self::Rulings(ways))
            }
            _ => None,
        })
    }

    /// How far the wall departs from the line `run` over a length of `far`, or a part of it above `enough` where that is
    /// reached first.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn departs(
        &self,
        run: Vec3,
        (far, enough): (f64, f64),
        walk: &mut Walk<'_>,
    ) -> Result<f64, InsertError> {
        walk.step()?;
        Ok(match self {
            Self::Across(n) => n.dot(run).abs() * far,
            Self::Axis(z) => z.cross(run).length() * far,
            Self::Rulings(ways) => {
                let mut most = 0.0_f64;
                for d in ways {
                    walk.step()?;
                    most = most.max(d.cross(run).length() * far);
                    if most > enough {
                        break;
                    }
                }
                most
            }
        })
    }
}

/// The lines tried for [`own_run`], and those that hold.
struct Tried<'a> {
    walls: &'a [Ways],
    normal: Vec3,
    ahead: &'a FillAhead,
    zone: f64,
    /// The smallest greatest departure so far, the zone at most.
    least: f64,
    /// The runs that held when they were tried, each with its greatest departure and the reach taken for it.
    told: Vec<(f64, Vec3, f64)>,
}

impl Tried<'_> {
    /// How far two departures may differ and count as alike: nearer than the prism's own rounding may put them.
    fn same(&self) -> f64 {
        1e-3 * self.zone
    }

    /// Tries `line`, a unit way.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn line(&mut self, line: Vec3, walk: &mut Walk<'_>) -> Result<(), InsertError> {
        walk.step()?;
        let up = line.dot(self.normal);
        if up.abs() <= self.zone {
            return Ok(());
        }
        let run = if up < 0.0 { -line } else { line };
        let far = self.ahead.length(run, walk)?;
        let most = self.least + self.same();
        let mut departs = 0.0_f64;
        for wall in self.walls {
            departs = departs.max(wall.departs(run, (far, most), walk)?);
            if departs > most {
                return Ok(());
            }
        }
        if departs <= self.zone {
            self.least = self.least.min(departs);
            self.told.push((departs, run, far));
        }
        Ok(())
    }
}

/// [`own_run`] for the surfaces of the walls.
///
/// # Errors
///
/// A spent budget and a stop.
fn line_of<'a>(
    surfaces: impl Iterator<Item = &'a Surface>,
    normal: Vec3,
    ahead: &FillAhead,
    zone: f64,
    walk: &mut Walk<'_>,
) -> Result<Option<OwnLine>, InsertError> {
    let mut walls = Vec::new();
    for s in surfaces {
        let Some(ways) = Ways::of(s, walk)? else {
            return Ok(None);
        };
        walls.push(ways);
    }
    let mut tried = Tried {
        walls: &walls,
        normal,
        ahead,
        zone,
        least: zone,
        told: Vec::new(),
    };
    tried.line(normal, walk)?;
    for (i, wall) in walls.iter().enumerate() {
        walk.step()?;
        match wall {
            Ways::Axis(z) => tried.line(*z, walk)?,
            Ways::Rulings(ways) => {
                for d in ways {
                    tried.line(*d, walk)?;
                }
            }
            Ways::Across(n) => {
                for other in walls.iter().skip(i + 1) {
                    walk.step()?;
                    if let Ways::Across(m) = other {
                        let line = n.cross(*m);
                        if line.length() > 1e-6 {
                            tried.line(line * (1.0 / line.length()), walk)?;
                        }
                    }
                }
            }
        }
    }
    let same = tried.same();
    let mut best: Option<(Vec3, f64)> = None;
    for &(departs, run, far) in &tried.told {
        walk.step()?;
        let nearer = |b: Vec3| {
            (run.dot(normal).total_cmp(&b.dot(normal)))
                .then(run.x.total_cmp(&b.x))
                .then(run.y.total_cmp(&b.y))
                .then(run.z.total_cmp(&b.z))
                .is_ge()
        };
        if departs <= tried.least + same && best.is_none_or(|(b, _)| nearer(b)) {
            best = Some((run, far));
        }
    }
    let Some((run, far)) = best.filter(|(run, far)| run.cross(normal).length() * far > same) else {
        return Ok(None);
    };
    // behind the mouth the walls are in the body
    let reach = ahead.across.max(far);
    let mut all_along = true;
    for wall in &walls {
        if wall.departs(run, (reach, same), walk)? > same {
            all_along = false;
            break;
        }
    }
    Ok(Some(OwnLine {
        run,
        far,
        all_along,
    }))
}

/// More than the distance between any two points of the body: the diagonal of its box, rounded up.
fn diagonal(body: &Brep) -> f64 {
    let across = |b: Extent3d| squares(from_to(b.max(), b.min())).sqrt().hi;
    let own = body.bounding_box().map_or(f64::MAX, across);
    own.max(body.resolution().zone().mm()).min(f64::MAX)
}

/// How many body's diagonals a run is taken for where nothing bounds it. A choice, not a bound: over such a reach only
/// walls along one line to rounding stay by it, and all others count as a taper, also those that would stay within the
/// resolution over the fill itself. Square walls in a 10 mm cube, one off by 1e-8, depart by 1.7e-7 mm over the
/// diagonal and by 1.7e-4 over this.
const NO_BOUND: f64 = 1e3;

/// What is ahead of a cut's mouth in the fills of the asked concave edges round its support, to tell how far it runs
/// through them.
struct FillAhead {
    /// The support's normal, out of the material.
    up: Vec3,
    /// The fills, each by its section.
    fills: Vec<FillSection>,
    /// The body's [`diagonal`]: no run from one point of it to another is longer.
    across: f64,
    /// Where the fills are not read: the length taken for every run.
    whole: Option<f64>,
}

/// One fill in its section, as a mouth sees it.
struct FillSection {
    /// How high its blend stands over the support, at most; 0 where that is not told and `beside` counts alone.
    height: f64,
    /// The reach taken for a run that ends on the edge's other face, where that may stand higher than the blend: the
    /// body's diagonal, or [`NO_BOUND`] of them where the blend's height is not told. Else 0.
    beside: f64,
    /// For a straight edge between planes: the way from the edge along the support, how far from the edge the mouth
    /// begins, and the blend's feet, each along that way and up; with the ball's radius for a round.
    flat: Option<(Vec3, f64, [Vec2; 2], Option<f64>)>,
}

impl FillAhead {
    /// For a cut that runs from one point of the body to another, as a bore across the corner, or meets no fill.
    fn whole(body: &Brep) -> Self {
        let across = diagonal(body);
        Self {
            up: Vec3::Z,
            fills: Vec::new(),
            across,
            whole: Some(across),
        }
    }

    /// For a support not read: [`NO_BOUND`].
    fn unread(body: &Brep) -> Self {
        let whole = Self::whole(body);
        Self {
            whole: Some((NO_BOUND * whole.across).min(f64::MAX)),
            ..whole
        }
    }

    /// Reads the fills of `asks` on `support` over a mouth in the box of corners `mouth`: a straight edge between
    /// planes, or a plane's rim with a cylinder or a cone about its axis; any other by its size ([`FillSection::by_size`]).
    ///
    /// # Errors
    ///
    /// A spent budget and a stop, and those of [`crate::plan::character`].
    fn of(
        body: &Brep,
        support: FaceId,
        mouth: [Point3; 4],
        asks: &[BlendAsk],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, InsertError> {
        let zone = body.resolution().zone().mm();
        let read = |f: FaceId, budget: &mut Budget| {
            crate::flat::read_as(body, f, 1e-3 * zone, budget, cx.stop)
                .map_err(|h| InsertError::Plan(h.into()))
        };
        let Some(Surface::Plane(floor)) = read(support, budget)? else {
            return Ok(Self::unread(body));
        };
        let Some(up) = crate::runout::outward_of(body, support, &floor) else {
            return Ok(Self::unread(body));
        };
        let across = diagonal(body);
        let mut fills = Vec::new();
        for (ask, &e) in asks
            .iter()
            .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
        {
            Walk::new(budget, cx.stop).pay(1)?;
            let Some(edge) = body.edge(e) else { continue };
            let faces: Vec<_> = edge.fins().map(|fin| fin.face).collect();
            let &[a, b] = faces.as_slice() else { continue };
            if a == b || (a != support && b != support) {
                continue;
            }
            let bend = crate::plan::character(body, e, ask.size.scale().mm(), budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if !matches!(bend, Character::Sharp(Bend::Concave)) {
                continue;
            }
            let other = if a == support { b } else { a };
            let wall = read(other, budget)?;
            let fill = wall.and_then(|wall| {
                let on = (e, [a, b], usize::from(b == support));
                FillSection::of(body, on, (up, other, &wall), mouth, ask)
            });
            fills.push(fill.unwrap_or_else(|| FillSection::by_size(ask, across)));
        }
        if fills.is_empty() {
            return Ok(Self::whole(body));
        }
        Ok(Self {
            up,
            fills,
            across,
            whole: None,
        })
    }

    /// The reach taken for a cut along `run` from its mouth to the far end of the fills. An estimate: by a fill's section
    /// where it is read, else by its size and the body's diagonal, or [`NO_BOUND`] diagonals, which is no proof for a run
    /// that leaves the stock.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop: each fill is paid for before it is read.
    fn length(&self, run: Vec3, walk: &mut Walk<'_>) -> Result<f64, InsertError> {
        if let Some(whole) = self.whole {
            return Ok(whole);
        }
        let mut far = 0.0_f64;
        for fill in &self.fills {
            walk.step()?;
            far = far.max(fill.length(run, self.up));
        }
        Ok(far)
    }
}

impl FillSection {
    /// The fill of `ask` on an edge of a flat support that is not read, in a body `across` large. A ball of radius `r`
    /// on the support and all feet on it lie within `2 r` of its plane, and so does what runs between the feet and the
    /// support; a chord's ends and a chamfer's feet lie within the lengths asked. So a run that ends on the blend is
    /// told by its rise, and one that ends on the other face is no longer than `across`. An angle bounds nothing
    /// ([`NO_BOUND`]).
    fn by_size(ask: &BlendAsk, across: f64) -> Self {
        let size = match ask.size {
            Size::Chamfer(Chamfer::DistanceAngle { .. }) => None,
            Size::Touches(circle) => Size::ball_touching(circle, ask.section).ok(),
            _ => Some(ask.size.scale()),
        };
        Self {
            height: size.map_or(0.0, |s| 2.0 * s.mm()),
            beside: if size.is_some() {
                across
            } else {
                (NO_BOUND * across).min(f64::MAX)
            },
            flat: None,
        }
    }

    /// The fill of `ask` on the edge `e` of `faces`, the support the one at `at`, with the other face's surface `wall`.
    fn of(
        body: &Brep,
        (e, faces, at): (scx_brep::EdgeId, [FaceId; 2], usize),
        (up, other, wall): (Vec3, FaceId, &Surface),
        mouth: [Point3; 4],
        ask: &BlendAsk,
    ) -> Option<Self> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let back = |wedge: f64| {
            let b = ask
                .size
                .at_wedge(e, faces, wedge, ask.section)
                .ok()?
                .setbacks;
            Some([*b.get(at)?, *b.get(1 - at)?])
        };
        match (curve, wall) {
            (Curve::Line(_), Surface::Plane(p)) => {
                let out = crate::runout::outward_of(body, other, p)?;
                let cos = up.dot(out);
                let into = Vec3::from((out - up * cos).normalized()?);
                let rises = Vec3::from((up - out * cos).normalized()?);
                let wedge = fmath::acos(into.dot(rises).clamp(-1.0, 1.0));
                let [near, far] = back(wedge)?;
                let feet = [
                    Vec2::new(near, 0.0),
                    Vec2::new(far * rises.dot(into), far * rises.dot(up)),
                ];
                let from = curve.point(interval.min());
                let begins = (mouth.iter().map(|&q| (q - from).dot(into)))
                    .fold(f64::INFINITY, f64::min)
                    .max(0.0);
                let ball = near * fmath::tan(0.5 * wedge);
                let flat = match ask.section {
                    scx_surface::blend::Section::Circle => Some(Some(ball)),
                    scx_surface::blend::Section::Chord => Some(None),
                    _ => None,
                };
                Some(Self {
                    height: feet[1].y,
                    beside: 0.0,
                    flat: flat.map(|ball| (into, begins, feet, ball)),
                })
            }
            (Curve::Circle(c), Surface::Cylinder(_) | Surface::Cone(_)) => {
                let axis = Vec3::from(c.frame().z());
                let (own, half) = match wall {
                    Surface::Cylinder(w) => (w.frame(), 0.0),
                    Surface::Cone(w) => (w.frame(), w.half_angle()),
                    _ => return None,
                };
                // about the rim's own axis, which is square to the support
                let zone = body.resolution().zone().mm();
                let tilt = zone / c.radius().mm().max(zone);
                if Vec3::from(own.z()).cross(axis).length() > tilt
                    || (own.origin() - c.frame().origin()).cross(axis).length() > zone
                {
                    return None;
                }
                // the cone may lean over the support or away from it: the higher of the two fills
                let wedge = core::f64::consts::FRAC_PI_2 - half.abs();
                let high = |wedge: f64| Some(back(wedge)?[1] * fmath::sin(wedge));
                let height = high(wedge)?.max(high(core::f64::consts::PI - wedge)?);
                Some(Self {
                    height,
                    beside: 0.0,
                    flat: None,
                })
            }
            _ => None,
        }
    }

    /// The reach taken for a line along `run` from the mouth to the fill's far side: from the end of the mouth nearest
    /// to the edge, where it is longest. By the blend's section for a flat one, else by the fill's height and `beside`.
    fn length(&self, run: Vec3, up: Vec3) -> f64 {
        let rise = run.dot(up).abs();
        let most = (self.height / rise).max(self.beside);
        let Some((into, begins, [a, b], ball)) = self.flat else {
            return most;
        };
        let d = Vec2::new(run.dot(into) * run.dot(up).signum(), rise);
        let q = Vec2::new(begins, 0.0);
        if begins >= a.x {
            return 0.0;
        }
        let on_ball = ball.and_then(|r| {
            let m = q - (a + Vec2::new(0.0, r));
            let (p, half, c) = (d.dot(d), m.dot(d), m.dot(m) - r * r);
            let root = half * half - p * c;
            (root >= 0.0).then(|| (-half - root.sqrt()) / p)
        });
        let along = b - a;
        let across = d.x * along.y - d.y * along.x;
        let on_chord = ((a.x - q.x) * along.y - (a.y - q.y) * along.x) / across;
        // one that runs into the other face first has no end on the blend
        [on_ball, Some(on_chord)]
            .into_iter()
            .flatten()
            .filter(|t| *t >= 0.0)
            .fold(most, f64::min)
    }
}

/// Two arcs that make up one circle, as [`seen_along`] leaves a whole ellipse, as that circle with its seam where
/// the first begins: the cut's wall goes on as one face, also where it was two halves. Anything else as it is.
fn whole_circle(segs: Vec<Segment>) -> Vec<Segment> {
    let [
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        },
        Segment::Arc {
            centre: c,
            start: from,
            end: to,
            sense: way,
        },
    ] = segs[..]
    else {
        return segs;
    };
    if centre != c || start != to || end != from || sense != way {
        return segs;
    }
    let circle = Segment::circle_seamed_at(centre, (start - centre).length(), start, sense);
    circle.map_or(segs, |c| vec![c])
}

/// The refusal of a bore that is not carried across the corner.
fn not_carried(support: FaceId, other: FaceId, walls: &BTreeSet<FaceId>) -> InsertError {
    InsertError::Kept {
        face: support,
        cause: KeepError::BoreNotCarried {
            support,
            other,
            walls: walls.iter().copied().collect(),
        },
    }
}

/// The mouth `segs` of `frame` seen along `run`, in a frame square to it through the mouth's middle.
fn along_run(
    frame: &Frame,
    segs: &[Segment],
    run: Vec3,
    zone: f64,
) -> Option<(Frame, Vec<Segment>)> {
    let mut hull = scx_num::extent2d::Hull2d::EMPTY;
    for s in segs {
        hull.add_extent(s.bounds()?);
    }
    let b = hull.finish()?;
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let mid =
        frame.origin() + x * (0.5 * (b.x_min() + b.x_max())) + y * (0.5 * (b.y_min() + b.y_max()));
    let across = if x.dot(run).abs() <= y.dot(run).abs() {
        x
    } else {
        y
    };
    let to = Frame::new(mid, run, across - run * across.dot(run))?;
    let seen = seen_along(segs, frame, &to, zone)?;
    Some((to, seen))
}

/// The other mouth of the bore whose `walls` meet `support` in `rims`, in the other face of an asked
/// edge of the support. Such a bore crosses the open corner, so its walls say where it runs
/// between the two faces: along them, not along each face's normal (row PF8843: the wall's mouth,
/// carried along the wall's normal, took fill beside the bore from a chamfer of 2.76 on).
///
/// One bore is a cut at each loop, on the same stored walls, whose two mouths are proved one region seen
/// along those walls ([`one_outline`]): walls that are the same surfaces alone do not say so (two
/// pockets shaped as an L, one in each face, may share all six and leave out different corners). Where
/// that is not proved there is no pair, and each mouth keeps its own face's normal. Read from the body
/// alone, so the answer does not change with the blend's size or with the order of the asks; the two mouths
/// are read in one order from either side, so each names the other or neither does. Where the edge's other face
/// has none it is looked for in the whole body ([`opposite`], row PF8899: a tube round the bore holds it). `None` where
/// there is none.
///
/// # Errors
///
/// [`KeepError::BoreNotCarried`] where the walls of both mouths do not all run along one line (a taper), or the two outlines, or
/// whether their walls are the same, are not told and they do not stand square on `support`; a
/// spent budget and a stop.
fn across_corner(
    body: &Brep,
    support: FaceId,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    (normal, footbox, size): (Vec3, Extent3d, f64),
    asked: &BTreeSet<scx_brep::EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Crossing>, InsertError> {
    let Some(face) = body.face(support) else {
        return Ok(None);
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    // the way out of the material
    let solid = |side: FaceSide| face.shell(side).region().is_solid();
    let front = Vec3::from(plane.frame().z());
    let out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => front,
        (true, false) => -front,
        _ => return Ok(None),
    };
    let zone = body.resolution().zone().mm();
    let middle = |b: Extent3d| b.min() + (b.max() - b.min()) * 0.5;
    let here = middle(footbox);
    let mut others: BTreeSet<FaceId> = BTreeSet::new();
    for e in asked.iter().filter_map(|&e| body.edge(e)) {
        let on: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
        if on.contains(&support) {
            others.extend(on.into_iter().filter(|&f| f != support));
        }
    }
    let own_loop = face
        .loops()
        .find(|l| l.uses().any(|u| rims.contains(&u.edge().id())));
    let (Some(own_loop), Some(&mouth)) = (own_loop, rims.iter().next()) else {
        return Ok(None);
    };
    let mut stored: Option<Vec<(FaceId, Surface)>> = None;
    let mut apart: BTreeSet<scx_brep::EdgeId> = BTreeSet::new();
    for &other in &others {
        let Some(face) = body.face(other) else {
            continue;
        };
        for (l, record) in face.loops().zip(&face.record().loops) {
            budget.charge(1)?;
            if l.uses()
                .any(|u| asked.contains(&u.edge().id()) || rims.contains(&u.edge().id()))
            {
                continue;
            }
            if !loop_box(l).is_some_and(|b| (middle(b) - here).dot(out) > zone) {
                continue;
            }
            let theirs: BTreeSet<FaceId> = l
                .uses()
                .flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
                .filter(|&f| f != other)
                .collect();
            let near = if let Some(near) = &stored {
                near
            } else {
                stored.insert(read_walls(body, walls, budget, cx)?)
            };
            let far = read_walls(body, &theirs, budget, cx)?;
            let told = near.len() == walls.len() && far.len() == theirs.len();
            let in_other = |a: &(FaceId, Surface), of: &[(FaceId, Surface)]| {
                of.iter().any(|b| one_wall(body, a, b))
            };
            let same = told
                && near.iter().all(|a| in_other(a, &far))
                && far.iter().all(|a| in_other(a, near));
            let net = |(_, s): &(FaceId, Surface)| matches!(s, Surface::Nurbs(_));
            let nets = !told || near.iter().chain(&far).any(net);
            // two nets of one wall may be written in two ways, so walls not matched are not yet two cuts
            if theirs.is_empty()
                || !(same || nets)
                || !cut_at(body, l, (record, face.surface()), size, budget, cx)?
            {
                continue;
            }
            let Some(first) = l.uses().map(|u| u.edge().id()).min() else {
                continue;
            };
            // told here: one that goes on past this is another cut's
            apart.extend(l.uses().map(|u| u.edge().id()));
            let tilt = {
                let reach = body
                    .bounding_box()
                    .map_or(f64::INFINITY, |b| b.max_length());
                zone / reach.max(zone)
            };
            // Where the outlines are not told (a wall that stays a net, or a mouth's edge on a round wall
            // whose turn is not known) the cut goes on right along the face's normal from a mouth its walls
            // stand square on, and from no other: refused there until row PF8968 builds it.
            let square =
                near.len() == walls.len() && near.iter().all(|(_, s)| runs_along(s, normal, tilt));
            if nets {
                if square || !same && told && two_cuts(body, [own_loop, l], zone) {
                    continue;
                }
                return Err(not_carried(support, other, walls));
            }
            // from either mouth the same one is read first
            let ends = [(own_loop, near.as_slice()), (l, far.as_slice())];
            let [one, two] = if mouth < first {
                ends
            } else {
                let [a, b] = ends;
                [b, a]
            };
            let run = run_of(one.1).filter(|&run| {
                let straight = |(_, s): &(FaceId, Surface)| runs_along(s, run, tilt);
                one.1.iter().all(straight) && two.1.iter().all(straight)
            });
            let Some(run) = run else {
                return Err(not_carried(support, other, walls));
            };
            if run.dot(normal).abs() <= zone {
                continue;
            }
            match one_outline(body, one, two, run, zone) {
                Some(true) => {}
                None if !square => return Err(not_carried(support, other, walls)),
                _ => continue,
            }
            return Ok(Some(Crossing {
                run: if run.dot(normal) > 0.0 { run } else { -run },
                mouth,
                other: first,
                face: other,
                told: true,
            }));
        }
    }
    let near = match stored {
        Some(near) => near,
        None => read_walls(body, walls, budget, cx)?,
    };
    // the ways out of the edge's other faces, where all are planes that are told: none is for a mouth in a boss's end,
    // which is on no asked edge
    let mut faced: Option<Vec<Vec3>> = (!others.is_empty()).then(Vec::new);
    for &other in &others {
        let way = body.face(other).and_then(|f| {
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            let n = Vec3::from(p.frame().z());
            let solid = |side: FaceSide| f.shell(side).region().is_solid();
            match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                (false, true) => Some(n),
                (true, false) => Some(-n),
                _ => None,
            }
        });
        faced = faced.zip(way).map(|(mut ways, n)| {
            ways.push(n);
            ways
        });
    }
    let own = (own_loop, near.as_slice(), walls, mouth);
    opposite(
        body,
        own,
        (support, &apart, faced.as_deref()),
        (normal, out, size),
        budget,
        cx,
    )
}

/// The mouth the bore of [`across_corner`] opens to, wherever in the body it is (row PF8899): what holds it, a tube on
/// the edge's other face, one tied to the floor at a second foot or grown together with the part's side, does not matter.
/// It is read off the walls and not the loops: an edge of another face on one of the cut's own walls, ahead of the mouth and
/// not beside it seen along the cut, the hollow side of that wall, at a convex edge with a face that looks back at the mouth. An end
/// that looks away, as a bore's far mouth does, is not one it opens to.
///
/// Where the edge lies on a whole mouth proved one outline with this one, that is the other mouth, the nearest of them. Where it
/// is proved two cuts it is none. `apart` are the edges of mouths told so already, and `faced` the ways out of the edge's other faces: a
/// cut that goes away from them all has no mouth across the corner.
///
/// perf: PF8899: a look at the box of every face of the body for each cut under a concave fill that has no other mouth in the
/// edge's other face, and a certificate for each net that lies on its line.
///
/// # Errors
///
/// [`KeepError::BoreNotCarried`] where the walls do not all run along one line, such an edge is on no mouth that is told (one broken by a face's outline, a taper, a
/// spline wall) and the walls do not stand square on `support`; a spent budget and a stop.
fn opposite(
    body: &Brep,
    (own, near, walls, mouth): (
        scx_brep::Loop<'_>,
        &[(FaceId, Surface)],
        &BTreeSet<FaceId>,
        scx_brep::EdgeId,
    ),
    (support, apart, faced): (FaceId, &BTreeSet<scx_brep::EdgeId>, Option<&[Vec3]>),
    (normal, out, size): (Vec3, Vec3, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Crossing>, InsertError> {
    let zone = body.resolution().zone().mm();
    let reach = body
        .bounding_box()
        .map_or(f64::INFINITY, |b| b.max_length());
    let tilt = zone / reach.max(zone);
    let square = near.len() == walls.len() && near.iter().all(|(_, s)| runs_along(s, normal, tilt));
    let Some(here) = loop_box(own) else {
        return if square {
            Ok(None)
        } else {
            Err(not_carried(support, support, walls))
        };
    };
    let run = run_of(near)
        .filter(|&run| {
            near.len() == walls.len() && near.iter().all(|(_, s)| runs_along(s, run, tilt))
        })
        .map(|run| if run.dot(out) < 0.0 { -run } else { run });
    // one that goes away from the edge's other faces does not cross the corner, whatever stands on its line
    if run
        .zip(faced)
        .is_some_and(|(run, ways)| ways.iter().all(|n| run.dot(*n) >= 0.0))
    {
        return Ok(None);
    }
    // the two directions across the cut, where it is known to run straight
    let across = run
        .and_then(|run| {
            let x = if run.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            Frame::new(Point3::ORIGIN, run, x - run * x.dot(run))
        })
        .map(|f| [Vec3::from(f.x()), Vec3::from(f.y())]);
    let place = |b: Extent3d, d: Vec3| {
        b.corners()
            .into_iter()
            .map(|c| (c - Point3::ORIGIN).dot(d))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x), hi.max(x)]
            })
    };
    // what of the cut's section and of `b` is seen in one place along the cut, in each direction
    let shared = |b: Extent3d, d: Vec3| {
        let ([a0, a1], [b0, b1]) = (place(here, d), place(b, d));
        a1.min(b1) - a0.max(b0)
    };
    let on_line = |b: Extent3d| {
        let ahead = place(b, out)[1] - place(here, out)[0] > zone;
        ahead
            && across.is_none_or(|ds| {
                let [x, y] = ds.map(|d| shared(b, d));
                x >= -zone && y >= -zone && x.max(y) > zone
            })
    };
    let net = |(_, s): &(FaceId, Surface)| matches!(s, Surface::Nurbs(_));
    let spent = |why: crate::error::PlanError| match why {
        crate::error::PlanError::Exhausted(_) | crate::error::PlanError::Stopped => {
            Err(InsertError::Plan(why))
        }
        _ => Ok(()),
    };
    // an edge's middle, with the outward normals of its faces there
    let looks = |e: scx_brep::EdgeId, budget: &mut Budget| {
        let mid = body.edge(e).and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        });
        match crate::query::outward(body, e, budget, cx.stop) {
            Ok(sides) => Ok(mid.map(|p| (p, sides))),
            Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    };
    // which side of the surface `s` the material is on, by the outward normal `n` at `p`: with its normal, or against it
    let side = |s: &Surface, p: Point3, n: Vec3| match s {
        Surface::Plane(q) => Some(Vec3::from(q.frame().z()).dot(n) > 0.0),
        Surface::Cylinder(c) => {
            let (v, axis) = (p - c.frame().origin(), Vec3::from(c.frame().z()));
            Some((v - axis * v.dot(axis)).dot(n) > 0.0)
        }
        _ => None,
    };
    let mut hollow: Vec<Option<bool>> = Vec::with_capacity(near.len());
    for (w, s) in near {
        let rim = own
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.fins().any(|fin| fin.face == *w))
            .map(scx_brep::Edge::id);
        let seen = match rim {
            Some(e) => looks(e, budget)?,
            None => None,
        };
        hollow.push(seen.and_then(|(p, sides)| {
            let (_, n) = sides.into_iter().find(|(f, _)| f == w)?;
            side(s, p, n)
        }));
    }
    let mut found: BTreeSet<(FaceId, usize)> = BTreeSet::new();
    let all = {
        let mut walk = Walk::new(budget, cx.stop);
        body.faces_by(|n| walk.pay(n as u64))?
    };
    for w in all.into_iter().filter(|w| !walls.contains(&w.id())) {
        budget.charge(1)?;
        if w.bounding_box().is_some_and(|b| !on_line(b)) {
            continue;
        }
        let read = read_walls(body, &BTreeSet::from([w.id()]), budget, cx)?;
        // the walls it may be one surface with: one not told from a net is a net too
        let of: Vec<usize> = (0..near.len())
            .filter(|&k| {
                near.get(k)
                    .zip(read.first())
                    .is_none_or(|(a, b)| (net(a) && net(b)) || one_wall(body, a, b))
            })
            .collect();
        if of.is_empty() && near.len() == walls.len() {
            continue;
        }
        for e in w.uses().map(scx_brep::Use::edge) {
            budget.charge(1)?;
            let Some(g) = e.fins().map(|fin| fin.face).find(|&f| f != w.id()) else {
                continue;
            };
            if g == support
                || walls.contains(&g)
                || apart.contains(&e.id())
                || e.bounding_box().is_some_and(|b| !on_line(b))
            {
                continue;
            }
            match crate::plan::character(body, e.id(), size, budget, cx.stop) {
                Ok(Character::Sharp(Bend::Convex)) => {}
                Ok(_) => continue,
                Err(why) => spent(why)?,
            }
            if let Some((p, sides)) = looks(e.id(), budget)? {
                let of_face = |f: FaceId| sides.into_iter().find(|(h, _)| *h == f).map(|(_, n)| n);
                if of_face(g).is_some_and(|n| n.dot(run.unwrap_or(out)) >= 0.0) {
                    continue;
                }
                let filled = |&k: &usize| {
                    let ours = hollow.get(k).copied().flatten();
                    let theirs = near
                        .get(k)
                        .zip(of_face(w.id()))
                        .and_then(|((_, s), n)| side(s, p, n));
                    ours.zip(theirs).is_some_and(|(a, b)| a != b)
                };
                if !of.is_empty() && of.iter().all(filled) {
                    continue;
                }
            }
            let at = body.face(g).and_then(|g| {
                g.loops()
                    .position(|l| l.uses().any(|u| u.edge().id() == e.id()))
            });
            found.extend(at.map(|at| (g, at)));
        }
    }
    let mut untold = None;
    let mut best: Option<(f64, Crossing)> = None;
    for (g, at) in found {
        let Some(face) = body.face(g) else { continue };
        let Some((l, record)) = face.loops().zip(&face.record().loops).nth(at) else {
            continue;
        };
        let whole = match cut_at(body, l, (record, face.surface()), size, budget, cx) {
            Err(InsertError::Plan(why)) => {
                spent(why)?;
                false
            }
            told => told?,
        };
        if !whole {
            untold = Some(g);
            continue;
        }
        let theirs: BTreeSet<FaceId> = l
            .uses()
            .flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
            .filter(|&f| f != g)
            .collect();
        let far = read_walls(body, &theirs, budget, cx)?;
        let told = near.len() == walls.len() && far.len() == theirs.len();
        let in_other = |a: &(FaceId, Surface), of: &[(FaceId, Surface)]| {
            of.iter().any(|b| one_wall(body, a, b))
        };
        let same =
            told && near.iter().all(|a| in_other(a, &far)) && far.iter().all(|a| in_other(a, near));
        if !told || near.iter().chain(&far).any(net) {
            if same || !told || !two_cuts(body, [own, l], zone) {
                untold = Some(g);
            }
            continue;
        }
        if !same {
            continue;
        }
        let first = l.uses().map(|u| u.edge().id()).min();
        let (Some(run), Some(first)) = (run, first) else {
            untold = Some(g);
            continue;
        };
        // from either mouth the same one is read first
        let (us, them) = ((own, near), (l, far.as_slice()));
        let (one, two) = if mouth < first {
            (us, them)
        } else {
            (them, us)
        };
        match one_outline(body, one, two, run, zone) {
            Some(true) => {
                let off = loop_box(l).map_or(f64::INFINITY, |b| place(b, run)[0]);
                if best.is_none_or(|(d, _)| off < d) {
                    let run = if run.dot(normal) > 0.0 { run } else { -run };
                    let crossing = Crossing {
                        run,
                        mouth,
                        other: first,
                        face: g,
                        told: true,
                    };
                    best = Some((off, crossing));
                }
            }
            Some(false) => {}
            None => untold = Some(g),
        }
    }
    match untold {
        Some(other) if !square => match run {
            Some(run) => Ok(Some(Crossing {
                run: if run.dot(normal) > 0.0 { run } else { -run },
                mouth,
                other: mouth,
                face: other,
                told: false,
            })),
            None => Err(not_carried(support, other, walls)),
        },
        _ => Ok(best.map(|(_, crossing)| crossing)),
    }
}

/// Whether two mouths are proved to be of two cuts. A narrow sufficient case: `false` is no proof of one cut.
///
/// Two things are shown. Each mouth is the open end of one closed ring of walls that ends by itself ([`ring_of`]), so no face
/// between them is left uncounted: no step, no branch, no other cut they both run into. That alone does not make them
/// two: one straight cut across the open corner leaves such a ring on either side of it. So each ring is also carried
/// on, along its own corner lines and rulings, over all the way there is between the two along some direction, and
/// the places it can come to ([`Ring::carried`]) lie strictly apart from the other's.
///
/// The convention: a cut goes on straight across the open corner. The body holds nothing of a cut there, so one that jogs in
/// the open air between its mouths can not be known, and its mouths are taken for two cuts'.
fn two_cuts(body: &Brep, mouths: [scx_brep::Loop<'_>; 2], zone: f64) -> bool {
    let [Some(near), Some(far)] = mouths.map(|l| ring_of(body, l, zone)) else {
        return false;
    };
    let rings = [near, far];
    let [one, two] = &rings;
    let shared = one
        .walls
        .iter()
        .any(|w| (two.walls.iter()).any(|v| core::ptr::eq(w.surface(), v.surface())));
    let ends_on_other = rings.iter().any(|r| {
        mouths
            .iter()
            .any(|m| core::ptr::eq(m.face().surface(), r.end.face().surface()))
    });
    let [Some(p), Some(q)] = mouths.map(loop_box) else {
        return false;
    };
    if shared || ends_on_other {
        return false;
    }
    let middle = |b: Extent3d| b.min() + (b.max() - b.min()) * 0.5;
    let about = middle(p);
    let between = middle(q) - about;
    let runs = ways(&one.walls).into_iter().chain(ways(&two.walls));
    runs.into_iter().any(|run| {
        // square to a straight side of either mouth, or from one middle to the other
        let sides = mouths.into_iter().flat_map(|l| {
            l.uses()
                .map(|u| run.cross(u.end().point() - u.start().point()))
                .collect::<Vec<_>>()
        });
        let along = exact(run);
        let heights = [one, two].map(|r| r.span(along, (about, zone), false));
        let [Some(h), Some(k)] = heights else {
            return false;
        };
        let both = h.hull(k);
        let way = round_up(both.hi - both.lo);
        sides
            .chain([between - run * (between.dot(run) / run.dot(run))])
            .filter_map(Vec3::normalized)
            .any(|m| {
                let m = exact(m.into());
                // perf: PF9064: the splines' own enclosures only where their control points do not tell the mouths apart
                [false, true].into_iter().any(|fine| {
                    let places =
                        [one, two].map(|r| r.carried((m, along), way, (about, zone), fine));
                    matches!(places, [Some(p), Some(q)] if apart(p, q))
                })
            })
    })
}

/// The walls of a cut from its mouth to where it ends ([`ring_of`]).
struct Ring<'a> {
    walls: Vec<scx_brep::Face<'a>>,
    /// The edges two of the walls meet in, or one of them meets itself in.
    corners: Vec<scx_brep::Edge<'a>>,
    mouth: scx_brep::Loop<'a>,
    /// The loop the walls end in: all of the cut's floor, or its way out of the body.
    end: scx_brep::Loop<'a>,
}

/// The ring of walls the `mouth` opens, where the body shows all of it: the faces across the mouth's edges, each of whose
/// other edges lies between two of them or on one loop of one face. That face is the cut's own floor, with no other
/// loop, or a flat one with the whole body behind it ([`behind`]), so that what leaves there has left the body. `None` for
/// anything else: a wall that meets a step or a branch, a ring that ends in another cut.
fn ring_of<'a>(body: &'a Brep, mouth: scx_brep::Loop<'a>, zone: f64) -> Option<Ring<'a>> {
    let own = mouth.face().id();
    let rim: BTreeSet<_> = mouth.uses().map(|u| u.edge().id()).collect();
    let mut faces = BTreeMap::new();
    for u in mouth.uses() {
        let mut across = u.edge().uses().filter(|w| w.face().id() != own);
        let (Some(w), None) = (across.next(), across.next()) else {
            return None;
        };
        faces.insert(w.face().id(), w.face());
    }
    let mut corners = BTreeMap::new();
    let mut last: BTreeMap<_, _> = BTreeMap::new();
    for (&id, face) in &faces {
        for u in face.uses() {
            let edge = u.edge();
            if edge.uses().count() != 2 {
                return None;
            }
            if rim.contains(&edge.id()) {
                continue;
            }
            let other = edge.uses().find(|w| w.face().id() != id);
            match other {
                Some(w) if !faces.contains_key(&w.face().id()) => {
                    last.insert(edge.id(), w);
                }
                _ => {
                    corners.insert(edge.id(), edge);
                }
            }
        }
    }
    let base = last.values().next()?.face();
    let end = base
        .loops()
        .find(|l| l.uses().any(|u| last.contains_key(&u.edge().id())))?;
    let ends: BTreeSet<_> = end.uses().map(|u| u.edge().id()).collect();
    let whole = ends.iter().eq(last.keys());
    // a floor of any shape closes the ring; a way out is told on a flat face
    let floor = base.loops().count() == 1;
    (whole && (floor || behind(body, base, zone))).then(|| Ring {
        walls: faces.into_values().collect(),
        corners: corners.into_values().collect(),
        mouth,
        end,
    })
}

/// Whether the whole body lies on one side of the flat face `base`: no edge known to the `zone` is stored more than the
/// zone past it. One known less well ([`loose`]) must stand clear of the face by all it may be off, so
/// one along the face itself, or by an obstruction, leaves the exit untold, however little looser it is. Every
/// face must be flat, a cylinder's or a net's of straight rulings: each of its points lies between two of its
/// edges' on such a line, so the edges tell.
fn behind(body: &Brep, base: scx_brep::Face<'_>, zone: f64) -> bool {
    let Surface::Plane(p) = base.surface() else {
        return false;
    };
    let ruled = |f: scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) => true,
        Surface::Nurbs(n) => !rulings(n, f.uv_cover()).is_empty(),
        _ => false,
    };
    if !body.faces().all(ruled) {
        return false;
    }
    let (n, o) = (exact(p.frame().z().into()), p.frame().origin());
    let mut all = Some(Ivl::from(0.0));
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let off = loose(e, zone);
        let spare = Ivl::from(if off > zone { -off } else { zone });
        let at = curve_span(curve, *interval, (n, o), false);
        all = all.zip(at).map(|(all, at)| {
            let (lo, hi) = (Ivl::from(at.lo) + spare, Ivl::from(at.hi) - spare);
            all.hull(Ivl::new(lo.lo.min(0.0), hi.hi.max(0.0)))
        });
    }
    all.is_some_and(|x| x.lo >= 0.0 || x.hi <= 0.0)
}

/// How far the edge, its ends and the pcurves of its faces may lie from each other: the largest of their records, no less than the
/// `zone`.
fn loose(e: scx_brep::Edge<'_>, zone: f64) -> f64 {
    let ends = [e.start().accuracy(), e.end().accuracy()];
    let own = [e.accuracy()].into_iter().chain(ends);
    own.chain(e.uses().map(scx_brep::Use::bound))
        .flatten()
        .fold(zone, |most, r| most.max(r.acc.length().mm()))
}

impl Ring<'_> {
    /// The places along `m`, counted from `about`, of the ring's two ends ([`span`]).
    fn span(&self, m: [Ivl; 3], from: (Point3, f64), fine: bool) -> Option<Ivl> {
        Some(span(self.mouth, m, from, fine)?.hull(span(self.end, m, from, fine)?))
    }

    /// The places along `m` that the ring comes to, carried on straight by up to `way` along `run` at either end: those of its
    /// ends, and as much more as the steepest of its lines goes along `m` for `way` along `run`. Its lines are the edges its
    /// walls meet in, from end to end with what they may be off ([`loose`]), a cylinder's axis and a net's rulings ([`lean`]);
    /// a flat wall lies between the two edges at its sides. `None` where one does not run on along `run`.
    fn carried(
        &self,
        (m, run): ([Ivl; 3], [Ivl; 3]),
        way: f64,
        from: (Point3, f64),
        fine: bool,
    ) -> Option<Ivl> {
        let zone = from.1;
        let mut most = 0.0_f64;
        for e in &self.corners {
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = e.shape()
            else {
                return None;
            };
            let off = round_up(2.0 * loose(*e, zone));
            let [p, q] = [e.start(), e.end()].map(|v| exact(v.point().to_vec()));
            most = most.max(steep(each(q, p, |q, p| q - p), (m, run), off)?);
        }
        for w in &self.walls {
            match w.surface() {
                Surface::Plane(_) => {}
                Surface::Cylinder(c) => {
                    most = most.max(steep(exact(c.frame().z().into()), (m, run), 0.0)?);
                }
                Surface::Nurbs(n) => most = most.max(lean(n, w.uv_cover(), (m, run))?),
                _ => return None,
            }
        }
        let far = (Ivl::from(way) * Ivl::from(most)).hi;
        let at = self.span(m, from, fine)? + Ivl::new(-far, far);
        at.is_finite().then_some(at)
    }
}

/// How far a line along `d` goes along `m` for one along `run`, each of its two parts off by up to `off`: the most, either way.
/// `None` where it may not go along `run` at all.
fn steep(d: [Ivl; 3], (m, run): ([Ivl; 3], [Ivl; 3]), off: f64) -> Option<f64> {
    let pad = Ivl::new(-off, off);
    let on = dot_over(d, run) + pad;
    if on.lo <= 0.0 && on.hi >= 0.0 {
        return None;
    }
    let s = (dot_over(d, m) + pad) / on;
    s.is_finite().then(|| s.mag())
}

/// The most any ruling of the net over the box `uv` goes along `m` for one along `run`, either way. A ruling is a sum of those at the
/// control points with weights not negative, so where these all go one way along `run`, how far it goes along `m` for
/// one along `run` is an average of what they do, and the steepest of them bounds it. Where they do not, one between two
/// may go along `run` hardly at all while each of them does, and that family of rulings tells nothing. A net straight both ways
/// has rulings along the cut and across it: the smaller bound of the two holds. `None` where neither tells.
fn lean(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    uv: Option<Extent2d>,
    (m, run): ([Ivl; 3], [Ivl; 3]),
) -> Option<f64> {
    let most = |lines: Vec<[Ivl; 3]>| {
        let on = |d: &[Ivl; 3]| dot_over(*d, run);
        let one_way = lines.iter().all(|d| on(d).lo > 0.0) || lines.iter().all(|d| on(d).hi < 0.0);
        let mut each = lines.iter().map(|&d| steep(d, (m, run), 0.0));
        let most = each.try_fold(0.0_f64, |most, s| Some(most.max(s?)));
        most.filter(|_| one_way)
    };
    let families = rulings(n, uv).into_iter();
    families.filter_map(most).min_by(f64::total_cmp)
}

/// Each family of straight rulings the net has over the box `uv` ([`NurbsSurface::ruling_pairs`], of the net and of it
/// [`NurbsSurface::swapped`]): the rulings at its control points, from one end to the other, times their weight. The two ends of each
/// have one positive weight, and `uv` keeps to the knots' domain across them, where the basis is nowhere negative; so every ruling is
/// straight and evenly run, along a sum of these with weights not negative.
///
/// [`NurbsSurface::ruling_pairs`]: scx_nurbs_surface::NurbsSurface::ruling_pairs
/// [`NurbsSurface::swapped`]: scx_nurbs_surface::NurbsSurface::swapped
fn rulings(n: &scx_nurbs_surface::NurbsSurface<3>, uv: Option<Extent2d>) -> Vec<Vec<[Ivl; 3]>> {
    let Some(uv) = uv else { return vec![] };
    let (u, v) = ((uv.x_min(), uv.x_max()), (uv.y_min(), uv.y_max()));
    let family = |n: &scx_nurbs_surface::NurbsSurface<3>, [u, v]: [(f64, f64); 2]| {
        let points = n.weighted_points().unwrap_or_else(|| n.points());
        // as `ruling_pairs` chooses
        let in_u = n.degree(ParamAxis::U) == 1 && points.nrows() == 2;
        let (across, (lo, hi)) = if in_u {
            (ParamAxis::V, v)
        } else {
            (ParamAxis::U, u)
        };
        let (from, to) = n.knot_vector(across).ends();
        if lo < from || hi > to {
            return None;
        }
        let weight = |i, j| n.weights().map_or(Some(1.0), |w| w.get(i, j).copied());
        n.ruling_pairs()?
            .into_iter()
            .map(|[(i, j), (k, l)]| {
                let (p, q) = (*points.get(i, j)?, *points.get(k, l)?);
                let (w, v) = (weight(i, j)?, weight(k, l)?);
                (w == v && w > 0.0).then(|| each(q.map(Ivl::from), p.map(Ivl::from), |q, p| q - p))
            })
            .collect::<Option<Vec<_>>>()
    };
    let both = [family(n, [u, v]), family(&n.swapped(), [v, u])];
    both.into_iter().flatten().collect()
}

/// Whether the places `p` and `q` lie strictly apart.
fn apart(p: Ivl, q: Ivl) -> bool {
    p.hi < q.lo || q.hi < p.lo
}

fn each(a: [Ivl; 3], b: [Ivl; 3], f: impl Fn(Ivl, Ivl) -> Ivl) -> [Ivl; 3] {
    let ([a, b, c], [p, q, r]) = (a, b);
    [f(a, p), f(b, q), f(c, r)]
}

fn dot_over(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let [x, y, z] = each(a, b, |a, b| a * b);
    x + y + z
}

fn exact(v: Vec3) -> [Ivl; 3] {
    v.to_array().map(Ivl::from)
}

/// The ways the `walls` may run, to be tried: each cylinder's axis, the line of the two flat walls nearest to square, and
/// each net's first step along either of its parameters.
fn ways(walls: &[scx_brep::Face<'_>]) -> Vec<Vec3> {
    let normals = || {
        walls.iter().filter_map(|w| match w.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
            _ => None,
        })
    };
    let flats = normals()
        .flat_map(|n| normals().map(move |m| n.cross(m)))
        .max_by(|a, b| a.length().total_cmp(&b.length()));
    let others = walls.iter().flat_map(|w| match w.surface() {
        Surface::Cylinder(c) => vec![c.frame().z().into()],
        Surface::Nurbs(n) => {
            let points = n.points();
            let (first, up, along) = (points.get(0, 0), points.get(1, 0), points.get(0, 1));
            let step = |to: Option<&[f64; 3]>| {
                let ([a, b, c], [d, e, f]) = (*first?, *to?);
                Some(Vec3::new(d - a, e - b, f - c))
            };
            [step(up), step(along)].into_iter().flatten().collect()
        }
        _ => vec![],
    });
    flats
        .into_iter()
        .chain(others)
        .filter_map(|v| v.normalized().map(Vec3::from))
        .collect()
}

/// The places along `m`, counted from `about`, of the whole mouth `l`: every edge and its ends, with what they may be off ([`loose`]).
/// `None` where an edge is not enclosed.
fn span(
    l: scx_brep::Loop<'_>,
    m: [Ivl; 3],
    (about, zone): (Point3, f64),
    fine: bool,
) -> Option<Ivl> {
    let mut all: Option<Ivl> = None;
    let mut add = |x: Ivl, off: f64| {
        let x = x + Ivl::new(-off, off);
        all = Some(all.map_or(x, |a| a.hull(x)));
    };
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let off = loose(edge, zone);
        add(curve_span(curve, *interval, (m, about), fine)?, off);
        for v in [u.start(), u.end()] {
            add(place(exact(v.point().to_vec()), m, about), off);
        }
    }
    all.filter(|x| x.is_finite())
}

/// The place of `p` along `m`, counted from `about`.
fn place(p: [Ivl; 3], m: [Ivl; 3], about: Point3) -> Ivl {
    let o = exact(about.to_vec());
    dot_over(each(p, o, |p, o| p - o), m)
}

/// The places along `m`, counted from `about`, of `curve` over `interval`: a line's ends, a whole circle or ellipse, and a
/// spline's every stored control point, the homogeneous one over its weight, however little of the spline is
/// asked (the points computed for a piece may lose the one that carries its bulge), cut down where `fine` to what the spline's own
/// enclosures over the interval's pieces hold. `None` for a weight not positive, an
/// interval past the knots' domain, and any other curve.
fn curve_span(
    curve: &Curve,
    interval: Extent1d,
    (m, about): ([Ivl; 3], Point3),
    fine: bool,
) -> Option<Ivl> {
    // as far along `m` as the two half axes go together
    let round = |f: &Frame, [a, b]: [f64; 2]| {
        let go = |axis: Vec3, r: f64| (dot_over(exact(axis), m) * Ivl::from(r)).square();
        let r = (go(f.x().into(), a) + go(f.y().into(), b)).sqrt().hi;
        place(exact(f.origin().to_vec()), m, about) + Ivl::new(-r, r)
    };
    match curve {
        Curve::Line(l) => {
            let at = |t: f64| {
                let p = l.point_over(Ivl::from(t));
                place([p.x, p.y, p.z], m, about)
            };
            Some(at(interval.min()).hull(at(interval.max())))
        }
        Curve::Circle(c) => Some(round(c.frame(), [c.radius().mm(); 2])),
        Curve::Ellipse(c) => Some(round(c.frame(), [c.semi_x().mm(), c.semi_y().mm()])),
        Curve::Nurbs(n) => {
            let domain = n.domain();
            if !(domain.min() <= interval.min() && interval.max() <= domain.max()) {
                return None;
            }
            let points = n.weighted_points().unwrap_or_else(|| n.points());
            let mut all: Option<Ivl> = None;
            for (i, p) in points.iter().enumerate() {
                let w = n.weights().map_or(Some(1.0), |w| w.get(i).copied())?;
                if !(w > 0.0 && w.is_finite()) {
                    return None;
                }
                let at = place(p.map(|x| Ivl::from(x) / Ivl::from(w)), m, about);
                if !at.is_finite() {
                    return None;
                }
                all = Some(all.map_or(at, |a| a.hull(at)));
            }
            if !fine {
                return all;
            }
            // enough pieces to tell mouths a hundredth of their size apart
            let pieces = 256;
            let at = |k: u32| {
                let t = f64::from(k) / f64::from(pieces);
                interval.min() * (1.0 - t) + interval.max() * t
            };
            let mut own = place(
                n.point_over(Ivl::from(interval.min()), scx_nurbs::Approach::Above),
                m,
                about,
            )
            .hull(place(
                n.point_over(Ivl::from(interval.max()), scx_nurbs::Approach::Below),
                m,
                about,
            ));
            for k in 0..pieces {
                let u = Ivl::new(at(k), at(k + 1));
                let over = place(n.point_over(u, scx_nurbs::Approach::Above), m, about);
                if !over.is_finite() {
                    return all;
                }
                own = own.hull(over);
            }
            // both hold all of it, so what they share does
            all.map(|a| Ivl::new(a.lo.max(own.lo), a.hi.min(own.hi)))
                .filter(|x| x.lo <= x.hi)
        }
        _ => None,
    }
}

/// Whether the loop `l`, `record`ed on its face's surface, is the mouth of a cut: a hole in the face, every
/// edge of it convex. A boss may stand on the same walls.
///
/// # Errors
///
/// A spent budget and a stop.
fn cut_at(
    body: &Brep,
    l: scx_brep::Loop<'_>,
    (record, surface): (&scx_brep::LoopRecord, &Surface),
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut walk = Walk::new(budget, cx.stop);
    walk.steps(record.uses.len())?;
    if walk.is_outer(record, surface)?.told() != Some(false) {
        return Ok(false);
    }
    for u in l.uses() {
        let bend = crate::plan::character(body, u.edge().id(), size, budget, cx.stop)
            .map_err(InsertError::Plan)?;
        if !matches!(bend, Character::Sharp(Bend::Convex)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether two mouths, each a loop with its walls, are one region seen along `run`, to within the
/// `zone`: the same corners in turn, joined along the same walls, and along a round wall by the same arc,
/// whichever way each loop runs and wherever either is split. A full circle has no corner and is told by
/// its wall and its turn. Only flat and round walls are read; `None` where an
/// outline is not told ([`outline_along`]).
fn one_outline(
    body: &Brep,
    (one, walls): (scx_brep::Loop<'_>, &[(FaceId, Surface)]),
    (two, theirs): (scx_brep::Loop<'_>, &[(FaceId, Surface)]),
    run: Vec3,
    zone: f64,
) -> Option<bool> {
    let at = one.uses().next().map(|u| u.start().point())?;
    let across = if run.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let to = Frame::new(at, run, across - run * across.dot(run))?;
    let read = |l, own: &[(FaceId, Surface)]| outline_along(body, l, own, walls, &to);
    let (a, b) = (read(one, walls)?, read(two, theirs)?);
    let alike = |p: &Side, q: &Side, corners: bool| {
        p.wall == q.wall
            && (!corners || (p.start - q.start).length() <= zone)
            && (p.turn - q.turn).abs() * p.radius.max(q.radius) <= zone
    };
    Some(match (a.as_slice(), b.as_slice()) {
        // one wall all round
        ([p], [q]) => {
            (p.turn - core::f64::consts::TAU).abs() * p.radius <= zone
                && p.radius > 0.0
                && alike(p, q, false)
        }
        _ => {
            a.len() == b.len()
                && (0..b.len()).any(|k| {
                    a.iter()
                        .zip(b.iter().cycle().skip(k))
                        .all(|(p, q)| alike(p, q, true))
                })
        }
    })
}

/// A side of a mouth's outline seen along its walls ([`outline_along`]).
struct Side {
    /// Its wall, by its place among the walls read against.
    wall: usize,
    /// Where it starts.
    start: Point2,
    /// The angle a round wall's arc turns by, left positive; 0 along a flat one.
    turn: f64,
    /// A round wall's radius, 0 for any other.
    radius: f64,
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The angle, left positive, by which `curve` over `interval`, run `forward` or back, turns on a round wall
/// about the wall's axis, `seen` along `to`'s normal as `centre`. A circle or an ellipse on the wall is seen as its circle, at the
/// curve's own parameter up to a start, so its interval is the angle, the way its own sense runs; a rational quadratic turns by its
/// spans, each an arc of known sense.
fn turn_along(
    (curve, interval): (&Curve, &Extent1d),
    forward: bool,
    centre: Point2,
    to: &Frame,
    seen: &impl Fn(Point3) -> Point2,
) -> Option<f64> {
    let own = |frame: &Frame, sense: Sense| {
        let left = Vec3::from(frame.z()).dot(to.z().into()) * sense.sign() > 0.0;
        if left == forward {
            interval.length()
        } else {
            -interval.length()
        }
    };
    match curve {
        Curve::Circle(c) => Some(own(c.frame(), c.sense())),
        Curve::Ellipse(e) => Some(own(e.frame(), e.sense())),
        Curve::Nurbs(n) => {
            let mut turn = 0.0;
            for span in elliptic_spans(n, interval, seen)? {
                let Segment::Ellipse {
                    start, end, sense, ..
                } = span
                else {
                    return None;
                };
                let (a, b) = (start - centre, end - centre);
                let by = fmath::atan2(cross(a, b), a.x * b.x + a.y * b.y);
                let tau = core::f64::consts::TAU;
                turn += match sense {
                    Sense::Forward if by < 0.0 => by + tau,
                    Sense::Reversed if by > 0.0 => by - tau,
                    _ => by,
                };
            }
            Some(if forward { turn } else { -turn })
        }
        _ => None,
    }
}

/// The sides of loop `l` seen along `to`'s normal, run through leftwards about the mouth, one for each stretch on one
/// wall however often it is split. `own` are the walls at the loop, each named by the one of `walls` it is
/// one surface with. `None` where a wall is neither flat nor round, or an edge on a round one is not a
/// circle, an ellipse or a Boolean's rational quadratic, whose turn is known ([`turn_along`]).
fn outline_along(
    body: &Brep,
    l: scx_brep::Loop<'_>,
    own: &[(FaceId, Surface)],
    walls: &[(FaceId, Surface)],
    to: &Frame,
) -> Option<Vec<Side>> {
    let (o, x, y) = (to.origin(), Vec3::from(to.x()), Vec3::from(to.y()));
    let seen = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut sides: Vec<Side> = Vec::new();
    // twice the area inside, by its corners and its arcs' bows
    let mut area = 0.0;
    let mut from = None;
    for u in l.uses() {
        let edge = u.edge();
        let wall = own
            .iter()
            .find(|(f, _)| edge.fins().any(|fin| fin.face == *f))?;
        let place = walls.iter().position(|w| one_wall(body, w, wall))?;
        let (p, q) = (seen(u.start().point()), seen(u.end().point()));
        let (turn, radius) = match &wall.1 {
            Surface::Plane(_) => (0.0, 0.0),
            Surface::Cylinder(c) => {
                let centre = seen(c.frame().origin());
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return None;
                };
                let forward = matches!(u.sense(), Sense::Forward);
                let on = (curve, interval);
                (turn_along(on, forward, centre, to, &seen)?, c.radius().mm())
            }
            _ => return None,
        };
        let base = *from.get_or_insert(p);
        area += cross(p - base, q - base) + radius * radius * (turn - fmath::sin(turn));
        sides.push(Side {
            wall: place,
            start: p,
            turn,
            radius,
        });
    }
    if area < 0.0 {
        // the same outline the other way: each side starts where the next one did
        let starts: Vec<Point2> = sides.iter().map(|s| s.start).collect();
        for (side, &next) in sides.iter_mut().zip(starts.iter().cycle().skip(1)) {
            side.start = next;
            side.turn = -side.turn;
        }
        sides.reverse();
    }
    // the first side starts at a corner, so no stretch is cut by where the loop starts
    let corner = (0..sides.len()).find(|&k| {
        let before = sides.get((k + sides.len() - 1) % sides.len());
        sides
            .get(k)
            .zip(before)
            .is_some_and(|(a, b)| a.wall != b.wall)
    });
    sides.rotate_left(corner.unwrap_or(0));
    let mut out: Vec<Side> = Vec::new();
    for side in sides {
        match out.last_mut() {
            Some(last) if last.wall == side.wall => last.turn += side.turn,
            _ => out.push(side),
        }
    }
    Some(out)
}

/// The surfaces of `faces`, a net's read as the plane, cylinder or cone it is proved to be within the
/// approximation tolerance. A face without a `uv` box is left out.
///
/// perf: PF8843: a certificate a net wall, only for cuts under a concave blend's fill on a face
/// with another loop in the edge's other face.
pub(crate) fn read_walls(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(FaceId, Surface)>, InsertError> {
    let mut out = Vec::with_capacity(faces.len());
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        let own = face.surface();
        let read = match own {
            Surface::Nurbs(_) => {
                let Some(over) = face.uv_box() else { continue };
                let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
                    continue;
                };
                match scx_surface::recognize(own, &over, acc, budget, cx.stop) {
                    Ok(r) => r.filter(|r| r.deviation <= acc.length()).map(|r| r.surface),
                    Err(scx_surface::SurfaceError::Exhausted(x)) => {
                        return Err(InsertError::Exhausted(x));
                    }
                    Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
                    Err(_) => None,
                }
            }
            _ => None,
        };
        out.push((f, read.unwrap_or_else(|| own.clone())));
    }
    Ok(out)
}

/// Whether walls `a` and `b` are one stored surface: the same record, or two analytic records alike to
/// their own rounding; for one read from a net, alike within the zone.
pub(crate) fn one_wall(body: &Brep, a: &(FaceId, Surface), b: &(FaceId, Surface)) -> bool {
    let (Some(f), Some(g)) = (body.face(a.0), body.face(b.0)) else {
        return false;
    };
    let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    if net(f) || net(g) {
        let boxes = f.bounding_box().zip(g.bounding_box());
        return boxes.is_some_and(|(p, q)| {
            scx_surface::same_surface(&a.1, &b.1, &p.union(q), body.resolution())
        });
    }
    crate::own_splits::one_point_set(f, g, &a.1, &b.1).is_some()
}

/// The one direction the `walls` can all run along: a cylinder's axis, or the line two planes
/// meet in.
fn run_of(walls: &[(FaceId, Surface)]) -> Option<Vec3> {
    let own = walls.iter().find_map(|(_, s)| match s {
        Surface::Cylinder(c) => Some(Vec3::from(c.frame().z())),
        _ => None,
    });
    let normals = || {
        walls.iter().filter_map(|(_, s)| match s {
            Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
            _ => None,
        })
    };
    own.or_else(|| {
        // the pair nearest to square, whose line is best told
        normals()
            .flat_map(|n| normals().map(move |m| n.cross(m)))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .filter(|d| d.length() > 1e-6)
            .map(|d| d * (1.0 / d.length()))
    })
}

/// Of the two mouths of one bore ([`Crossing`]) that are both kept, the one squarer to the bore makes
/// the prism, the first by its rim's edge where they are alike: one prism opens both. The two are proved one
/// outline along one line ([`one_outline`]), so which of them is taken does not change the prism.
fn pair_mouths(features: &mut [Feature]) {
    let ends: Vec<Option<(Crossing, f64)>> = features
        .iter()
        .map(|f| {
            let t = f.through.as_ref()?;
            let c = t.crossing?;
            Some((c, t.square))
        })
        .collect();
    for (f, end) in features.iter_mut().zip(&ends) {
        let (Some((c, square)), Some(t)) = (end, f.through.as_mut()) else {
            continue;
        };
        let opener = ends.iter().position(|end| {
            end.as_ref().is_some_and(|(d, theirs)| {
                d.mouth == c.other
                    && d.other == c.mouth
                    && theirs.total_cmp(square).then(c.mouth.cmp(&d.mouth)).is_gt()
            })
        });
        t.opened = opener;
    }
}

/// The segments `segs` in the plane of `from`, seen along the normal of `to`, in `to`'s plane
/// coordinates: a circle or an ellipse is an ellipse there, a circle where its axes are alike to
/// within `zone`. `None` where the planes are square to each other, and for a curve that is
/// neither these nor a line or a cubic.
fn seen_along(segs: &[Segment], from: &Frame, to: &Frame, zone: f64) -> Option<Vec<Segment>> {
    let (o, x, y) = (from.origin(), Vec3::from(from.x()), Vec3::from(from.y()));
    let (tx, ty) = (Vec3::from(to.x()), Vec3::from(to.y()));
    let dir = |v: Vec2| {
        let d = x * v.x + y * v.y;
        Vec2::new(d.dot(tx), d.dot(ty))
    };
    let at = {
        let d = o - to.origin();
        Point2::new(d.dot(tx), d.dot(ty))
    };
    let p = |q: Point2| at + dir(Vec2::new(q.x, q.y));
    let (ex, ey) = (dir(Vec2::new(1.0, 0.0)), dir(Vec2::new(0.0, 1.0)));
    let turn = ex.x * ey.y - ex.y * ey.x;
    if turn.abs() <= f64::EPSILON {
        return None;
    }
    let way = |s: Sense| if turn > 0.0 { s } else { s.reversed() };
    let round = |centre: Point2, u: Vec2, v: Vec2, start, end, sense| {
        let (major, minor) = principal_axes(dir(u), dir(v))?;
        let a = major.length();
        Some(if a - minor <= zone {
            Segment::arc(p(centre), p(start), p(end), way(sense))
        } else {
            Segment::Ellipse {
                centre: p(centre),
                major,
                ratio: minor / a,
                start: p(start),
                end: p(end),
                sense: way(sense),
            }
        })
    };
    let mut out = Vec::with_capacity(segs.len());
    for s in segs {
        match *s {
            Segment::Line { start, end } => out.push(Segment::line(p(start), p(end))),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = (start - centre).length();
                let (u, v) = (Vec2::new(r, 0.0), Vec2::new(0.0, r));
                out.push(round(centre, u, v, start, end, sense)?);
            }
            // two halves: a whole ellipse is no one arc
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let (u, v) = (Vec2::new(radius, 0.0), Vec2::new(0.0, radius));
                let out_to = Vec2::from(seam) * radius;
                let (one, two) = (centre + out_to, centre - out_to);
                out.push(round(centre, u, v, one, two, sense)?);
                out.push(round(centre, u, v, two, one, sense)?);
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let minor = Vec2::new(-major.y, major.x) * ratio;
                out.push(round(centre, major, minor, start, end, sense)?);
            }
            Segment::Cubic { start, c1, c2, end } => {
                out.push(Segment::cubic(p(start), p(c1), p(c2), p(end)));
            }
            _ => return None,
        }
    }
    Some(out)
}

/// The ellipse of the conjugate semi-diameters `u` and `v`: its major semi-axis and the length
/// of its minor one, from the eigenvalues of `u uᵀ + v vᵀ`. `None` for a flat one.
fn principal_axes(u: Vec2, v: Vec2) -> Option<(Vec2, f64)> {
    let (a00, a01, a11) = (
        u.x * u.x + v.x * v.x,
        u.x * u.y + v.x * v.y,
        u.y * u.y + v.y * v.y,
    );
    let (half, det_a) = ((a00 + a11) * 0.5, a00 * a11 - a01 * a01);
    let disc = (half * half - det_a).max(0.0).sqrt();
    let (l1, l2) = (half + disc, half - disc);
    if l2.is_nan() || l2 <= 0.0 {
        return None;
    }
    let e = if a01.abs() > 1e-15 * l1 {
        Vec2::new(l1 - a11, a01)
    } else if a00 >= a11 {
        Vec2::new(1.0, 0.0)
    } else {
        Vec2::new(0.0, 1.0)
    };
    Some((e * (l1.sqrt() / e.length()), l2.sqrt()))
}

/// The cuts in the flat faces of a boss on `support` other than its `walls` (its top, its steps),
/// each a loop inside one, blind or through (row PF8695), their faces taken out of the boss's
/// `faces`. The boss goes back on the round with them open, and the fill that covers the boss, and
/// what healed the body under it, stand in them: each goes on up through the fill from
/// its own mouth as a cut beside the boss does ([`Through`]).
fn bores(
    body: &Brep,
    support: FaceId,
    (walls, faces): (&BTreeSet<FaceId>, &mut BTreeSet<FaceId>),
    (size, asked): (f64, &BTreeSet<scx_brep::EdgeId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut found: Vec<Feature> = Vec::new();
    for &top in faces.iter() {
        let Some(face) = body.face(top).filter(|_| !walls.contains(&top)) else {
            continue;
        };
        // a net proved a plane is read as that, as its support is
        let read = if face.record().loops.len() > 1 {
            read_on(body, face, budget, cx)?
        } else {
            Some(face.surface().clone())
        };
        let Some(Surface::Plane(plane)) = read else {
            continue;
        };
        let (frame, normal) = (*plane.frame(), Vec3::from(plane.frame().z()));
        for (at, (l, record)) in face.loops().zip(&face.record().loops).enumerate() {
            let mut walk = Walk::new(budget, cx.stop);
            walk.steps(1 + record.uses.len())?;
            // one not told is not opened, and [`other_mouths`] guards its rim
            if walk.is_outer(record, face.surface())?.told() != Some(false) {
                continue;
            }
            let Some(footbox) = loop_box(l) else { continue };
            let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
            let planar = Some((normal, frame, footprint(l, &frame, normal, zone)));
            let of = (size, true, false, false);
            let cut = feature(
                body,
                top,
                (at, &rim, true),
                None,
                asked,
                (planar, footbox),
                of,
                budget,
                cx,
            )?;
            let Some(mut cut) = cut.filter(|c| c.faces.iter().all(|f| faces.contains(f))) else {
                continue;
            };
            let Some(through) = &mut cut.through else {
                continue;
            };
            // perf: PF8695: an extrusion and two Booleans more for each bore of a boss the fill
            // reaches
            through.base = support;
            found.push(cut);
        }
    }
    // the bore under a counterbore is a loop in its shoulder too: it goes with the whole
    found.sort_by_key(|c| core::cmp::Reverse(c.faces.len()));
    found.retain(|c| {
        let own = c.faces.iter().all(|f| faces.contains(f));
        for f in c.faces.iter().filter(|_| own) {
            faces.remove(f);
        }
        own
    });
    Ok(found)
}

/// The [`bores`] of a boss that stands on `support` on more feet than the one of rim `rim`, and the
/// [`other_mouths`] of what holes it has left: it stays on the body, as one that is no feature does, and the
/// bores are cuts of their own there. None for any other loop, and where the boss runs on to an asked edge.
///
/// # Errors
///
/// Those of [`feature`] and of [`other_mouths`].
fn on_feet(
    body: &Brep,
    support: FaceId,
    rim: &[scx_brep::EdgeId],
    (size, asked): (f64, &BTreeSet<scx_brep::EdgeId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<Feature>, Mouths), InsertError> {
    if let Some(found) = across_clear(body, support, rim, (size, asked), budget, cx)? {
        return Ok(found);
    }
    let none = || Ok((Vec::new(), Vec::new()));
    let mut walk = Walk::new(budget, cx.stop);
    let mut own = BTreeSet::new();
    let mut faces = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for &e in rim {
        walk.step()?;
        own.insert(e);
        for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
            walk.step()?;
            if fin.face != support {
                faces.insert(fin.face);
            }
        }
    }
    let mut front: Vec<FaceId> = faces.iter().copied().collect();
    let mut again = Vec::new();
    while let Some(f) = front.pop() {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return none();
        };
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if asked.contains(&e.id()) {
                return none();
            }
            for fin in e.fins() {
                walk.step()?;
                if fin.face == support {
                    walls.insert(f);
                    if !own.contains(&e.id()) {
                        again.push(e.id());
                    }
                } else if faces.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    if again.is_empty() {
        return none();
    }
    // it stands on each of them, or it is a cut
    for &e in rim.iter().chain(&again) {
        let bend = crate::plan::character(body, e, size, budget, cx.stop);
        if bend.map_err(InsertError::Plan)? != Character::Sharp(Bend::Concave) {
            return none();
        }
    }
    let bores = bores(
        body,
        support,
        (&walls, &mut faces),
        (size, asked),
        budget,
        cx,
    )?;
    let mouths = other_mouths(body, (support, &walls, &faces), size, budget, cx)?;
    Ok((bores, mouths))
}

/// The same of a boss across the mouth of a cut that the blend goes round by itself, its fill clear of that mouth
/// ([`Mouth::Clear`], [`beside`]): the fill still lies on the boss, and into a hole in it. Where the boss runs on
/// into the rest of the body, as by an arm to the wall or a bore through the part, no bore is a cut of its own:
/// what of it stands over the `support` has its holes watched, up to the faces of the asked edges. None for a
/// rim that does not bend both ways.
///
/// # Errors
///
/// Those of [`feature`] and of [`other_mouths`].
fn across_clear(
    body: &Brep,
    support: FaceId,
    rim: &[scx_brep::EdgeId],
    (size, asked): (f64, &BTreeSet<scx_brep::EdgeId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Vec<Feature>, Mouths)>, InsertError> {
    Walk::new(budget, cx.stop).steps(rim.len())?;
    let (mut risers, mut cut) = (BTreeSet::new(), BTreeSet::new());
    for &e in rim {
        let bend = crate::plan::character(body, e, size, budget, cx.stop);
        let to = match bend.map_err(InsertError::Plan)? {
            Character::Sharp(Bend::Concave) => &mut risers,
            Character::Sharp(Bend::Convex) => &mut cut,
            Character::Smooth => return Ok(None),
        };
        let mut walk = Walk::new(budget, cx.stop);
        for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
            walk.step()?;
            if fin.face != support {
                to.insert(fin.face);
            }
        }
    }
    if risers.is_empty() || cut.is_empty() {
        return Ok(None);
    }
    let mut walk = Walk::new(budget, cx.stop);
    let (Some(up), Some(o)) = (
        crate::runout::outward(body, support),
        (body.face(support)).and_then(|s| s.uses().map(|u| u.start().point()).next()),
    ) else {
        return Ok(None);
    };
    walk.steps(rim.len())?;
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let zone = body.resolution().zone().mm();
    for alone in [true, false] {
        let Some(mut boss) = standing_on(
            body,
            (support, (o, up), zone),
            (&risers, &cut, &rims),
            (asked, alone),
            &mut Walk::new(budget, cx.stop),
        )?
        else {
            continue;
        };
        // perf: PF12657: such a bore is lifted and opened again, a deletion and three Booleans each, also where the
        // fill keeps out of it; before, the blend went on with the bore in the boss
        let bores = if alone {
            bores(
                body,
                support,
                (&risers, &mut boss),
                (size, asked),
                budget,
                cx,
            )?
        } else {
            Vec::new()
        };
        let mut blind = Vec::new();
        for bore in bores {
            let of = (&bore, &boss, &cut);
            let ends = bore_ends(body, (support, up), of, &mut Walk::new(budget, cx.stop))?;
            if let Some(BoreEnds::Blind) = ends {
                blind.push(bore);
            } else {
                Walk::new(budget, cx.stop).steps(bore.faces.len())?;
                boss.extend(bore.faces);
            }
        }
        let mouths = other_mouths(body, (support, &risers, &boss), size, budget, cx)?;
        return Ok(Some((blind, mouths)));
    }
    Ok(None)
}

/// The faces of the boss with the walls `risers` at the rim `rims` of `support`, up to the walls `cut` of the cut it
/// lies across. `None` where it is to be `alone` and runs on to the support elsewhere or to an asked edge. Else
/// those of the faces reached that stand over the plane through `o` square to `up`, by more than `zone`, and are at
/// no asked edge.
///
/// # Errors
///
/// A spent budget and a stop.
fn standing_on(
    body: &Brep,
    (support, (o, up), zone): (FaceId, (Point3, Vec3), f64),
    (risers, cut, rims): (
        &BTreeSet<FaceId>,
        &BTreeSet<FaceId>,
        &BTreeSet<scx_brep::EdgeId>,
    ),
    (asked, alone): (&BTreeSet<scx_brep::EdgeId>, bool),
    walk: &mut Walk<'_>,
) -> Result<Option<BTreeSet<FaceId>>, InsertError> {
    walk.steps(2 * risers.len())?;
    let mut seen = risers.clone();
    let mut front: Vec<FaceId> = risers.iter().copied().collect();
    let mut boss = BTreeSet::new();
    while let Some(f) = front.pop() {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if !alone {
            let mut at_asked = false;
            for u in face.uses() {
                walk.step()?;
                at_asked |= asked.contains(&u.edge().id());
            }
            pay_range(face, walk)?;
            if at_asked || range_from(face, up, o).is_some_and(|r| r.hi <= zone) {
                continue;
            }
        }
        boss.insert(f);
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if alone && asked.contains(&e.id()) {
                return Ok(None);
            }
            for fin in e.fins() {
                walk.step()?;
                if fin.face == support {
                    if alone {
                        return Ok(None);
                    }
                } else if !cut.contains(&fin.face) && seen.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    Ok(Some(boss))
}

/// The edges [`other_mouths`] gives, each with a face of its hole.
type Mouths = Vec<(scx_brep::EdgeId, FaceId)>;

/// The edges of the holes in a boss that are none of its [`bores`], each with a face of the hole: those of
/// their mouths, and of all faces reached from them without crossing a mouth. A mouth's are the sharp convex
/// edges of the loops inside one of its `faces`, the smooth ones there that do not go on up ([`rises`]), and
/// those of a cylinder that is hollow and does not start at the boss's foot, `walls` being the faces that do.
/// A loop of which it is not told whether it is an inner one counts as one, but for the end of a band
/// ([`winds`]) that a face not hollow closes ([`hollow_face`]). A hollow cylinder that goes on to the boss's
/// foot, or is a [`groove`] over the `support`, with no mouth in a loop inside a face is the vault of a
/// passage under the boss, and no hole.
///
/// # Errors
///
/// Those of an edge's reading; a spent budget and a stop.
fn other_mouths(
    body: &Brep,
    (support, walls, faces): (FaceId, &BTreeSet<FaceId>, &BTreeSet<FaceId>),
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Mouths, InsertError> {
    let mut hollow = BTreeSet::new();
    let mut walk = Walk::new(budget, cx.stop);
    for &f in faces {
        walk.step()?;
        if walls.contains(&f) {
            continue;
        }
        // a net proved a cylinder is one here as well
        if let Some(face) = body.face(f)
            && let Some(round @ Surface::Cylinder(_)) = read_on(body, face, walk.budget, cx)?
            && solid_outside(face, &round)
        {
            hollow.insert(f);
        }
    }
    let near = inner_rims(body, (&hollow, faces), &mut walk)?;
    let mut holes = BTreeMap::new();
    let mut mouths = Vec::new();
    for (e, rim) in near {
        Walk::new(budget, cx.stop).step()?;
        let Rim { hole, band, .. } = rim;
        if band {
            let known = holes.get(&hole).copied();
            let is = match known {
                Some(is) => is,
                None => hollow_face(body, hole, budget, cx)?,
            };
            holes.insert(hole, is);
            if !is {
                continue;
            }
        }
        mouths.push((e, rim));
    }
    let mut found = Vec::new();
    // the holes with a rim in a loop inside a face
    let mut inner = BTreeSet::new();
    // the hollow cylinders in a face that looks at the support, along it, and those of the others read
    let mut grooves = BTreeSet::new();
    let mut read = BTreeSet::new();
    for (e, rim) in mouths {
        Walk::new(budget, cx.stop).step()?;
        let Rim { from, hole, .. } = rim;
        let bend = crate::plan::character(body, e, size, budget, cx.stop);
        let is = match bend.map_err(InsertError::Plan)? {
            Character::Sharp(bend) => bend == Bend::Convex,
            // a rounded mouth, or the foot of a rounded step
            Character::Smooth => rim.inner && !rises(body, from, hole, budget, cx)?,
        };
        if is {
            found.push((e, hole));
            if rim.inner || rim.band {
                inner.insert(hole);
            } else if read.insert((from, hole)) && groove(body, support, (from, hole), budget, cx)?
            {
                grooves.insert(hole);
            }
        }
    }
    let mut walk = Walk::new(budget, cx.stop);
    let mut rims = BTreeSet::new();
    for (e, _) in &found {
        walk.step()?;
        rims.insert(*e);
    }
    let mut seen = BTreeSet::new();
    let mut inside = BTreeSet::new();
    let mut mouths = Vec::new();
    for (_, hole) in found {
        walk.step()?;
        if !inside.insert(hole) {
            continue;
        }
        // one hole: its faces, and each of their edges with the face, those it shares with another too
        let mut own = Vec::new();
        let (mut under, mut told) = (false, false);
        let mut front = vec![hole];
        while let Some(f) = front.pop() {
            walk.step()?;
            under |= walls.contains(&f) || grooves.contains(&f);
            told |= inner.contains(&f);
            let Some(face) = body.face(f) else { continue };
            for u in face.uses() {
                walk.step()?;
                let e = u.edge();
                if seen.insert((e.id(), f)) {
                    own.push((e.id(), f));
                }
                if rims.contains(&e.id()) {
                    continue;
                }
                for fin in e.fins() {
                    walk.step()?;
                    if faces.contains(&fin.face) && inside.insert(fin.face) {
                        front.push(fin.face);
                    }
                }
            }
        }
        // the vault of a passage under the boss: the fill there is right
        if under && !told {
            continue;
        }
        mouths.append(&mut own);
    }
    Ok(mouths)
}

/// An edge that may be of a hole's mouth.
#[derive(Clone, Copy)]
struct Rim {
    /// The face the hole would be in, and the hole's.
    from: FaceId,
    hole: FaceId,
    /// Whether the loop it is in is the end of a band.
    band: bool,
    /// Whether it is in a loop inside `from`, and not only one of a hollow cylinder's: that may go on smoothly
    /// into its own floor.
    inner: bool,
}

/// Whether `f`, which goes on smoothly from a loop inside the flat face `from`, stands up from it and does not
/// go down into it. No for a `from` that is not flat, or where it is not read.
///
/// # Errors
///
/// A spent budget and a stop.
fn rises(
    body: &Brep,
    from: FaceId,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some(f) = body.face(f) else {
        return Ok(false);
    };
    let Some((at, out)) = out_of_flat(body, from, budget, cx)? else {
        return Ok(false);
    };
    pay_range(f, &mut Walk::new(budget, cx.stop))?;
    Ok(range_from(f, out, at).is_some_and(|r| r.lo >= -zone))
}

/// A point of the flat face `f` and the way out of the solid there; `None` where it is not read as flat.
///
/// # Errors
///
/// A spent budget and a stop.
fn out_of_flat(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Point3, Vec3)>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Some(Surface::Plane(plane)) = read_on(body, face, budget, cx)? else {
        return Ok(None);
    };
    let normal = Vec3::from(plane.frame().z());
    let turned = face.shell(FaceSide::Front).region().is_solid();
    let out = if turned { -normal } else { normal };
    Ok(Some((plane.frame().origin(), out)))
}

/// Whether the hollow cylinder `hole` is a groove open to the flat `support`: it runs along that rather than
/// out of it, and `from`, a face it is open in, is flat and looks at the support rather than past it. No
/// where one of them is not read.
///
/// # Errors
///
/// A spent budget and a stop.
fn groove(
    body: &Brep,
    support: FaceId,
    (from, hole): (FaceId, FaceId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some((_, up)) = out_of_flat(body, support, budget, cx)? else {
        return Ok(false);
    };
    let Some((_, out)) = out_of_flat(body, from, budget, cx)? else {
        return Ok(false);
    };
    let Some(hole) = body.face(hole) else {
        return Ok(false);
    };
    let Some(Surface::Cylinder(round)) = read_on(body, hole, budget, cx)? else {
        return Ok(false);
    };
    let half = core::f64::consts::FRAC_1_SQRT_2;
    Ok(out.dot(up) < -half && Vec3::from(round.frame().z()).dot(up).abs() < half)
}

/// The edges [`other_mouths`] looks at between two of `faces`, all of those of the `hollow` ones among them.
///
/// # Errors
///
/// A spent budget and a stop.
fn inner_rims(
    body: &Brep,
    (hollow, faces): (&BTreeSet<FaceId>, &BTreeSet<FaceId>),
    walk: &mut Walk<'_>,
) -> Result<BTreeMap<scx_brep::EdgeId, Rim>, InsertError> {
    let mut near = BTreeMap::new();
    for &f in faces {
        walk.step()?;
        let Some(face) = body.face(f) else { continue };
        let hollow = hollow.contains(&f);
        let record = face.record();
        for (l, read) in face.loops().zip(&record.loops) {
            walk.steps(1 + read.uses.len())?;
            let outer = if hollow || record.loops.len() < 2 {
                Some(!hollow)
            } else {
                walk.is_outer(read, face.surface())?.told()
            };
            if outer == Some(true) {
                continue;
            }
            let mut band = false;
            if outer.is_none() {
                walk.steps(read.uses.len())?;
                band = winds(read, face.surface());
            }
            for u in l.uses() {
                let e = u.edge();
                let mut other = None;
                for fin in e.fins() {
                    walk.step()?;
                    if fin.face != f {
                        other = Some(fin.face);
                        break;
                    }
                }
                let Some(g) = other.filter(|g| faces.contains(g)) else {
                    continue;
                };
                let (from, hole) = if hollow { (g, f) } else { (f, g) };
                let inner = !hollow && !band;
                let seen = Rim {
                    from,
                    hole,
                    band,
                    inner,
                };
                // one seen as a hole's from either face is one
                let kept = near.entry(e.id()).or_insert(seen);
                if inner || !band && !kept.inner {
                    *kept = seen;
                }
            }
        }
    }
    Ok(near)
}

/// The surface of `face` as what it is proved over the face ([`crate::flat::read_as`]), where nets are read so.
///
/// # Errors
///
/// A spent budget and a stop.
fn read_on(
    body: &Brep,
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, InsertError> {
    if !cx.promotes() {
        return Ok(Some(face.surface().clone()));
    }
    // the recognition reads the box of the face's loops, which may not have been read before
    if matches!(face.surface(), Surface::Nurbs(_)) {
        let mut walk = Walk::new(budget, cx.stop);
        face.uv_box_by(|n| walk.pay(n))?;
    }
    let near = 1e-3 * body.resolution().zone().mm();
    crate::flat::read_as(body, face.id(), near, budget, cx.stop)
        .map_err(|h| InsertError::Plan(h.into()))
}

/// Whether the face `f` across the end of a band goes down into the boss: a flat one does not, nor does a
/// cylinder, a cone or a ball with the solid inside it, a dome or a taper. Any other may.
///
/// # Errors
///
/// A spent budget and a stop.
fn hollow_face(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(true);
    };
    Ok(match read_on(body, face, budget, cx)? {
        Some(Surface::Plane(_)) => false,
        Some(round @ (Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_))) => {
            solid_outside(face, &round)
        }
        _ => true,
    })
}

/// Whether the solid is on the side of `face` away from the axis or the middle of `round`, the cylinder, cone
/// or ball it is: its normal looks there, or the other way where it is turned over.
fn solid_outside(face: scx_brep::Face<'_>, round: &Surface) -> bool {
    let sense = match round {
        Surface::Cylinder(s) => s.sense(),
        Surface::Cone(s) => s.sense(),
        Surface::Sphere(s) => s.sense(),
        _ => return false,
    };
    let out = match sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    };
    face.shell(out).region().is_solid()
}

/// Refuses a boss on `at` where the fill stands in one of its holes that nothing opens, each of the `holes`
/// an edge of one with its face, and the face the boss stands on ([`Feature::mouths`], [`Standing`]). A fill
/// comes into a hole over its rim or up from under the boss, and then it meets a face of the hole: each of
/// its edges is there still, one piece from the same end to the same, and each of its faces in one piece
/// with no edge but those. `changes` lead from `body` to `at`, the boss there as `back`
/// says; `adding` are the concave asked edges.
///
/// # Errors
///
/// [`KeepError::SealedCut`]; a spent budget and a stop.
fn mouths_open(
    body: &Brep,
    (at, changes, back): (&Brep, &Changes, Back),
    (holes, adding): (
        &[(FaceId, scx_brep::EdgeId, FaceId)],
        &BTreeSet<scx_brep::EdgeId>,
    ),
    walk: &mut Walk<'_>,
) -> Result<(), InsertError> {
    if holes.is_empty() {
        return Ok(());
    }
    let mut left = BTreeMap::new();
    let mut round = BTreeMap::new();
    for &(_, e, hole) in holes {
        walk.step()?;
        left.insert(e, Vec::new());
        round.insert(hole, Vec::new());
    }
    let edge = |o: Origin| match o {
        Origin::Operand(TAKEN_OFF, Entity::Edge(e)) if back == Back::Put => Some(e),
        Origin::Edge(e) => Some(e),
        _ => None,
    };
    pieces(&changes.edges, &mut left, back, edge, walk)?;
    let face = |o: Origin| match o {
        Origin::Operand(TAKEN_OFF, Entity::Face(f)) if back == Back::Put => Some(f),
        Origin::Face(f) => Some(f),
        _ => None,
    };
    pieces(&changes.faces, &mut round, back, face, walk)?;
    let mut old = BTreeSet::new();
    for pieces in left.values() {
        walk.steps(1 + pieces.len())?;
        old.extend(pieces.iter().copied());
    }
    let mut changed = BTreeSet::new();
    for (f, pieces) in &round {
        walk.step()?;
        let now = match pieces[..] {
            [now] => at.face(now),
            _ => None,
        };
        let mut same = now.is_some();
        for u in now.into_iter().flat_map(scx_brep::Face::uses) {
            walk.step()?;
            same &= old.contains(&u.edge().id());
        }
        if !same {
            changed.insert(*f);
        }
    }
    let ends =
        |b: &Brep, e: scx_brep::EdgeId| b.edge(e).map(|e| [e.start().point(), e.end().point()]);
    let zone = body.resolution().zone().mm();
    let near = |p: Point3, q: Point3| (p - q).length() <= zone;
    for &(support, e, hole) in holes {
        walk.step()?;
        let pieces = left.get(&e).map_or(&[][..], Vec::as_slice);
        let whole = match pieces {
            &[now] => ends(body, e)
                .zip(ends(at, now))
                .is_some_and(|([a, b], [p, q])| {
                    near(a, p) && near(b, q) || near(a, q) && near(b, p)
                }),
            _ => false,
        };
        if whole && !changed.contains(&hole) {
            continue;
        }
        walk.steps(adding.len())?;
        let ours = |a: &&scx_brep::EdgeId| {
            (body.edge(**a)).is_some_and(|a| a.fins().any(|x| x.face == support))
        };
        let by = adding.iter().find(ours).or_else(|| adding.first());
        return Err(InsertError::Kept {
            face: support,
            cause: KeepError::SealedCut {
                edge: by.copied().unwrap_or(e),
                cut: vec![hole],
            },
        });
    }
    Ok(())
}

/// Adds to each entity of `of` what the changes `c` made of it, `named` telling whose an origin is, and where
/// it stayed on the body the entity itself, if it is there still.
///
/// # Errors
///
/// A spent budget and a stop.
fn pieces<I: Copy + Ord>(
    c: &scx_brep::EntityChanges<I>,
    of: &mut BTreeMap<I, Vec<I>>,
    back: Back,
    named: impl Fn(Origin) -> Option<I>,
    walk: &mut Walk<'_>,
) -> Result<(), InsertError> {
    if back == Back::Stayed {
        let mut gone = BTreeSet::new();
        let merged = c.merged.iter().map(|m| m.absorbed.as_slice());
        for list in core::iter::once(c.removed.as_slice()).chain(merged) {
            walk.step()?;
            for id in list {
                walk.step()?;
                if of.contains_key(id) {
                    gone.insert(*id);
                }
            }
        }
        for (id, pieces) in of.iter_mut() {
            walk.step()?;
            if !gone.contains(id) {
                pieces.push(*id);
            }
        }
    }
    for (now, origins) in &c.created {
        walk.steps(1 + origins.as_slice().len())?;
        for &o in origins {
            if let Some(pieces) = named(o).and_then(|id| of.get_mut(&id)) {
                pieces.push(*now);
            }
        }
    }
    Ok(())
}

/// Whether `faces` and those of the `bores` meet no face but each other, `support` and, by a bore,
/// the faces it comes out in.
fn cut_off(body: &Brep, support: FaceId, faces: &BTreeSet<FaceId>, bores: &[Feature]) -> bool {
    faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .all(|f| f == support || faces.contains(&f) || bores.iter().any(|b| b.faces.contains(&f)))
}

/// The faces of a cut through the body, from its `walls` at the mouth `rims` on `support` as far
/// as its other mouths: the holes it leaves in other faces, whose surfaces heal over them (row
/// `PF7986`: a counterbore's floor and the bore under it go with its wall; the wall gone alone, its
/// floor stood over nothing). A bore that leaves through a window's ceiling ends there: the window
/// is no part of it. Where it has an asked edge, its other mouths' too, where it
/// reaches the support another way, a mouth it shares with the outline of a face, or where that is
/// not told, `None`: a concave round then goes by the cut's walls alone.
fn to_other_mouths(
    body: &Brep,
    support: FaceId,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    asked: &BTreeSet<scx_brep::EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<BTreeSet<FaceId>>, InsertError> {
    let mut faces = walls.clone();
    let mut front: Vec<FaceId> = walls.iter().copied().collect();
    // the edges of the holes told already, each with the face it is a hole of
    let mut holes = BTreeSet::new();
    while let Some(f) = front.pop() {
        walk.step()?;
        let Some(face) = body.face(f) else {
            continue;
        };
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if asked.contains(&e.id()) {
                return Ok(None);
            }
            for fin in e.fins() {
                walk.step()?;
                let g = fin.face;
                if faces.contains(&g) || holes.contains(&(g, e.id())) {
                    continue;
                }
                if g == support {
                    return Ok(None);
                }
                match hole_in(body, g, e.id(), walk)? {
                    Some((true, l)) => {
                        for u in l.uses() {
                            walk.step()?;
                            holes.insert((g, u.edge().id()));
                        }
                    }
                    Some((false, _)) => {
                        faces.insert(g);
                        front.push(g);
                    }
                    None => return Ok(None),
                }
            }
        }
    }
    Ok(Some(faces))
}

/// The loop of `g` that `e` is in, and whether it bounds a hole; `None` where that is not told.
///
/// # Errors
///
/// A spent budget and a stop.
fn hole_in<'b>(
    body: &'b Brep,
    g: FaceId,
    e: scx_brep::EdgeId,
    walk: &mut Walk<'_>,
) -> Result<Option<(bool, scx_brep::Loop<'b>)>, InsertError> {
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    for (l, record) in face.loops().zip(&face.record().loops) {
        let mut on = false;
        for u in l.uses() {
            walk.step()?;
            if u.edge().id() == e {
                on = true;
                break;
            }
        }
        if !on {
            continue;
        }
        let hole = match walk.is_outer(record, face.surface())? {
            Outer::Unread => None,
            Outer::Read(Some(outer)) => Some(!outer),
            Outer::Read(None) => {
                for _ in &record.uses {
                    walk.step()?;
                }
                // a band's end; round a ball it may as well be a hole about its pole
                (winds(record, face.surface()) && !matches!(face.surface(), Surface::Sphere(_)))
                    .then_some(false)
            }
        };
        return Ok(hole.map(|h| (h, l)));
    }
    Ok(None)
}

/// Whether loop `l` runs round a period of `surface`, as each end of a band does: its uses' runs in uv
/// add up to a turn, and to none round a hole or an outline.
fn winds(l: &scx_brep::LoopRecord, surface: &Surface) -> bool {
    let mut run = Vec2::new(0.0, 0.0);
    for u in &l.uses {
        if let UseGeom::Pcurve { curve, interval } = &u.geom {
            run += (curve.point(interval.max()) - curve.point(interval.min())) * u.sense.sign();
        }
    }
    let d = surface.domain();
    [(d.u.period(), run.x), (d.v.period(), run.y)]
        .into_iter()
        .any(|(period, run)| period.is_some_and(|p| run.abs() > 0.5 * p))
}

/// [`cut_inside`], also for a cut with steps: a cylinder below its mouth, along the footprint's
/// normal, whose whole circle lies in the footprint `segs` (the bore under a counterbore), bounds
/// nothing outside the prism, whichever side of it the cut is on, so it is left out of that
/// reading.
fn steps_inside(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    (up, frame, footbox): (Vec3, &Frame, Extent3d),
    segs: &[Segment],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let inside = |faces: &BTreeSet<FaceId>| {
        cut_inside(body, faces, (walls, rims), (up, frame), footbox, zone)
    };
    if inside(faces) {
        return Ok(true);
    }
    // a floor or a shoulder that is a net and level is read as the plane it is
    let mut level = BTreeSet::new();
    let mut walk = Walk::new(budget, cx.stop);
    for &f in faces.difference(walls) {
        walk.step()?;
        let Some(face) = body.face(f) else { continue };
        if matches!(face.surface(), Surface::Nurbs(_)) {
            pay_range(face, &mut walk)?;
            if range_from(face, up, frame.origin()).is_some_and(|r| r.hi - r.lo <= zone) {
                level.insert(f);
            }
        }
    }
    let apart: BTreeSet<FaceId> = faces.difference(&level).copied().collect();
    let faces = &apart;
    if !level.is_empty() && inside(faces) {
        return Ok(true);
    }
    let Ok(foot) = Region::new(segs.to_vec(), Vec::new(), res) else {
        return Ok(false);
    };
    let mut left = faces.clone();
    for &f in faces.difference(walls) {
        let Some(face) = body.face(f) else { continue };
        let read = if cx.promotes() {
            crate::flat::read_as(body, f, 1e-3 * zone, budget, cx.stop)
                .map_err(|h| InsertError::Plan(h.into()))?
        } else {
            Some(face.surface().clone())
        };
        let Some(Surface::Cylinder(c)) = read else {
            continue;
        };
        let Some(b) = face.bounding_box() else {
            continue;
        };
        // along the normal to within the zone, from the mouth to the face's far end
        let depth = b
            .corners()
            .into_iter()
            .map(|p| (p - frame.origin()).dot(up).abs())
            .fold(b.max_length(), f64::max);
        let axis: Vec3 = c.frame().z().into();
        if axis.cross(up).length() * depth > zone {
            continue;
        }
        // its axis at the footprint's plane
        let d = c.frame().origin() - frame.origin();
        let d = d - axis * (d.dot(up) / axis.dot(up));
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let centre = Point2::new(d.dot(x), d.dot(y));
        let circle = Segment::circle(centre, c.radius().mm(), Sense::Forward);
        let Ok(disc) = Region::new(vec![circle], Vec::new(), res) else {
            continue;
        };
        match scx_planar::boolean(&[&disc], &[&foot], RegionOp::Subtract, res, budget, cx.stop) {
            Ok(out) if out.is_empty() => {
                left.remove(&f);
            }
            Err(RegionBooleanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(RegionBooleanError::Stopped) => return Err(InsertError::Stopped),
            // outside, or not told so
            Ok(_) | Err(_) => {}
        }
    }
    Ok(left.len() < faces.len() && inside(&left))
}

/// Whether the `faces` of a cut keep inside its footprint's prism to within the zone, all the way
/// down: its `walls` run along `up` to an angle of the zone over the cut's own depth, each
/// face as [`inside_column`] reads it, and so does each edge that leaves a corner of its mouth
/// `rims` (two walls that meet at a small angle cross along a line that leans more than either).
/// What is not told so counts as outside: then what the cut's deletion fills is taken away by
/// itself, which is right for any cut and only costs more.
fn cut_inside(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    (up, frame): (Vec3, &Frame),
    footbox: Extent3d,
    zone: f64,
) -> bool {
    let o = frame.origin();
    let boxes: Option<Vec<Extent3d>> = faces
        .iter()
        .map(|&f| body.face(f).and_then(scx_brep::Face::bounding_box))
        .collect();
    let Some(boxes) = boxes else {
        return false;
    };
    let reach = boxes
        .into_iter()
        .flat_map(|b| b.corners())
        .map(|c| (c - o).dot(up).abs())
        .fold(footbox.max_length(), f64::max);
    let own = |e: &scx_brep::Edge<'_>| {
        let mut on: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
        on.dedup();
        on.len() > 1
    };
    faces
        .iter()
        .all(|&f| inside_column(body, f, walls, up, frame, reach, zone))
        && side_edges(body, rims)
            .filter_map(|e| body.edge(e))
            .filter(own)
            .all(|e| (e.end().point() - e.start().point()).cross(up).length() <= zone)
}

/// Whether wall `w` runs along `up`, to the angle `tilt`: a plane, a cylinder or a swept NURBS.
fn upright(body: &Brep, w: FaceId, up: Vec3, tilt: f64) -> bool {
    body.face(w)
        .is_some_and(|face| runs_along(face.surface(), up, tilt))
}

/// Whether the wall `s` runs along `up` to within `tilt` ([`upright`]).
fn runs_along(s: &Surface, up: Vec3, tilt: f64) -> bool {
    let along = |z: Vec3| z.cross(up).length() <= tilt;
    match s {
        Surface::Plane(p) => Vec3::from(p.frame().z()).dot(up).abs() <= tilt,
        Surface::Cylinder(c) => along(c.frame().z().into()),
        Surface::Nurbs(n) => swept_along(n, along),
        _ => false,
    }
}

/// Whether a straight side edge at a corner of a boss's foot `rims` leans from `up` by more than
/// `tilt`: two walls that meet at a small angle, each upright to it, cross along a line that may
/// lean many times as far, and the boss's tip with it.
fn corners_lean(body: &Brep, rims: &BTreeSet<scx_brep::EdgeId>, up: Vec3, tilt: f64) -> bool {
    side_edges(body, rims)
        .filter_map(|e| body.edge(e))
        .any(|e| {
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            let d = e.end().point() - e.start().point();
            straight && d.cross(up).length() > tilt * d.length()
        })
}

/// The edges that leave the corners of a boss's foot `rims`.
fn side_edges(
    body: &Brep,
    rims: &BTreeSet<scx_brep::EdgeId>,
) -> impl Iterator<Item = scx_brep::EdgeId> {
    let corners: BTreeSet<_> = rims
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let leaving: BTreeSet<_> = corners
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .flat_map(|v| v.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
        .filter(|e| !rims.contains(e))
        .collect();
    leaving.into_iter()
}

/// The least depth below `frame`'s plane at which a boss's sides `walls`, carried on below its
/// foot `rims`, come together, of those read in closed form: a cone's apex, a sphere's lowest
/// point, a ring torus's turn, a straight foot edge whose two corners, each running on along the
/// straight side edge that leaves it, meet, and the lowest point of a circle or an ellipse that
/// two sides cross along.
fn sides_meet(
    body: &Brep,
    walls: &BTreeSet<FaceId>,
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
) -> Option<f64> {
    let up: Vec3 = frame.z().into();
    let depth = |p: Point3| (frame.origin() - p).dot(up);
    let ends = walls.iter().filter_map(|&w| match body.face(w)?.surface() {
        Surface::Cone(c) => Some(depth(c.pole().point)),
        Surface::Sphere(s) => Some(depth(s.frame().origin()) + s.radius().mm()),
        // where the tube turns up again, at its nearer side
        Surface::Torus(t) => {
            let axis: Vec3 = t.frame().z().into();
            let tilt = (up - axis * axis.dot(up)).length();
            Some(depth(t.frame().origin()) + t.minor().mm() - t.major().mm() * tilt)
        }
        _ => None,
    });
    // how a foot corner moves along the plane for each unit down
    let run = |v: scx_brep::VertexId| -> Option<Vec3> {
        let mut sides = body.vertex(v)?.edges().filter(|e| !rims.contains(&e.id()));
        let (side, None) = (sides.next()?, sides.next()) else {
            return None;
        };
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = side.shape()
        else {
            return None;
        };
        let d = side.end().point() - side.start().point();
        let climb = d.dot(up);
        (climb.abs() > 1e-9 * d.length()).then(|| up - d * (1.0 / climb))
    };
    let edges = rims.iter().filter_map(|&e| {
        let edge = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let (a, b) = (edge.start(), edge.end());
        let span = b.point() - a.point();
        let closing = (run(a.id())? - run(b.id())?).dot(span);
        (closing > 0.0).then(|| span.dot(span) / closing)
    });
    // two sides that cross along a conic part company at its lowest point: their corner goes no
    // further down (a lens of two crossing cylinders shrinks to nothing there)
    let turns = side_edges(body, rims).filter_map(|e| {
        let EdgeShape::Curve { curve, .. } = body.edge(e)?.shape() else {
            return None;
        };
        let (f, a, b) = match curve {
            Curve::Ellipse(c) => (c.frame(), c.semi_x().mm(), c.semi_y().mm()),
            Curve::Circle(c) => (c.frame(), c.radius().mm(), c.radius().mm()),
            _ => return None,
        };
        let (x, y): (Vec3, Vec3) = (f.x().into(), f.y().into());
        Some(depth(f.origin()) + fmath::hypot(a * x.dot(up), b * y.dot(up)))
    });
    ends.chain(edges)
        .chain(turns)
        .filter(|h| *h > 0.0)
        .reduce(f64::min)
}

/// Where a boss's faces lie to the plane it stands on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Above {
    /// Proved on its side of it.
    Yes,
    /// Some of them reaches past it.
    No,
    /// Not read.
    Untold,
}

/// Whether every one of a boss's `faces` is proved to stand on the z side of `frame`'s plane, its
/// support's, or below it by no more than its footprint may lie off that plane: the body's
/// resolution and the records of the edges `rims` of the footprint. A face is read by its range
/// along z, never by its box, which in a turned part reaches below the plane by as much as it is
/// wide; where the range dips under a face that does not (a cylinder leaning over the support, row
/// `PF7002`), by its edges. [`Above::Untold`] too where a face has no finite range.
///
/// # Errors
///
/// A spent budget or a stop.
fn stands_above(
    body: &Brep,
    faces: &[FaceId],
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Above, InsertError> {
    let up: Vec3 = frame.z().into();
    let foot = frame.origin().to_vec().dot(up);
    let off = rims
        .iter()
        .filter_map(|&e| body.edge(e)?.accuracy())
        .map(|a| a.acc.length().mm())
        .fold(0.0, f64::max)
        + body.resolution().zone().mm();
    let mut told = Above::Yes;
    for &f in faces {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        let Some(face) = body.face(f) else {
            return Ok(Above::Untold);
        };
        let (Ok(range), Some(b)) = (scx_bodyq::face_range_along(face, up), face.bounding_box())
        else {
            return Ok(Above::Untold);
        };
        // what the sums lose to rounding at these coordinates
        let far = [b.min(), b.max(), frame.origin()]
            .iter()
            .flat_map(|p| p.to_array().map(f64::abs))
            .fold(1.0, f64::max);
        let floor = -off - 64.0 * f64::EPSILON * far;
        if !(range.lo.is_finite() && range.hi.is_finite() && floor.is_finite()) {
            return Ok(Above::Untold);
        }
        if range.lo - foot < floor {
            match edges_hold_above(body, f, rims, frame, floor, budget, cx)? {
                Above::Yes => {}
                Above::Untold => told = Above::Untold,
                Above::No => return Ok(Above::No),
            }
        }
    }
    Ok(told)
}

/// Whether face `f` of a boss is proved to keep above `floor` along `frame`'s z by its edges: those
/// of `rims`, its footprint's, lie on the frame's plane. The face's least height is at an edge, or
/// at a point of it where its surface is level: none on a plane or a cylinder, where the height is
/// linear along each line, a cone's apex, a ball's or a ring torus's lowest point
/// ([`lowest_point`]); on any other surface no such point is proved to lie below `floor`
/// ([`level_below`]). [`Above::Untold`] where an edge or such a point is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn edges_hold_above(
    body: &Brep,
    f: FaceId,
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
    mut floor: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Above, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(Above::Untold);
    };
    let up: Vec3 = frame.z().into();
    let mut rise = 0.0;
    let lowest = match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) => None,
        Surface::Cone(c) => Some(c.pole().point),
        s @ (Surface::Sphere(_) | Surface::Torus(_)) => match lowest_point(s, up) {
            Some((p, more)) => {
                rise = more;
                Some(p)
            }
            None => return Ok(Above::Untold),
        },
        s => {
            let Some(uv) = face.uv_box() else {
                return Ok(Above::Untold);
            };
            if level_below(s, uv, frame, floor, budget, cx)? {
                return Ok(Above::Untold);
            }
            None
        }
    };
    if let Some(p) = lowest {
        let height = (p - frame.origin()).dot(up);
        // clear only where the least there is stands at or above the floor
        if !(height.is_finite() && height - rise >= floor) {
            match scx_bodyq::face_contains(body, f, p, budget, cx.stop) {
                Ok(false) => {}
                Err(BodyqError::Cancelled) => return Err(InsertError::Stopped),
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(InsertError::Exhausted(scx_num::budget::Exhausted { limit }));
                }
                Ok(true) if height + rise < floor => return Ok(Above::No),
                Ok(true) | Err(_) => return Ok(Above::Untold),
            }
            // a lowest point in the face but a hair from the one read has an edge between them, no
            // more than `rise` above it
            floor += rise;
        }
    }
    for u in face.uses() {
        let e = u.edge().id();
        if rims.contains(&e) {
            continue;
        }
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        let Some(seen) = Framed::new(body, e, frame) else {
            return Ok(Above::Untold);
        };
        // a point of it below the floor (told as the lowest value there is), or a stretch not
        // told from one
        let tol = body.resolution().zone().mm() / 16.0;
        let low = seen.least(tol, budget, cx.stop, |_, _, piece| {
            let [_, _, [least, most]] = piece.spans;
            if least.is_finite() && most.is_finite() && least >= floor {
                Found::Clear
            } else if piece.mid.z < floor {
                Found::At(f64::NEG_INFINITY)
            } else {
                Found::Above(least.max(f64::MIN))
            }
        })?;
        match low {
            None => {}
            Some(f64::NEG_INFINITY) => return Ok(Above::No),
            Some(_) => return Ok(Above::Untold),
        }
    }
    Ok(Above::Yes)
}

/// The lowest point along `up` of a sphere or a ring torus, and how far its height may lie from the
/// least there is, and the surface's between the two: every other point where such a surface is level is its
/// highest or a saddle, or one of a level circle of them (a torus about `up`).
///
/// **A torus.** With `up = (x, y, z)` in the torus's frame and `p` the length of `(x, y)`, the
/// height at the angle `a` round the axis from the lowest side and `b` round the tube is
/// `-(R + r cos b) p cos a + r z sin b`, least where `a = 0`, `cos b = p`, `sin b = -z`. The point
/// is built from those, so it is on the tube however small `p` is.
///
/// Round the axis the height is a linear function of the unit vector `(cos a, sin a)`, least where that
/// is `-(x, y) / p`. With `(x, y)` read `e` off as a vector, each unit vector's height is read within
/// `e` for each 1 from the axis; the one least by the reading is then at most `2 e` above the least,
/// whatever `p` is. The same holds round the tube with `(p, z)`. So the point read is at most
/// `2 e (R + 2 r)` above the lowest one, and its own coordinates, from the torus's origin, are rounded
/// besides. A true lowest point in the face with the point read outside it has the face's boundary
/// between the two within that rise, and the edges are read as well.
///
/// `None` for a torus whose tube reaches its axis, and any other surface.
fn lowest_point(s: &Surface, up: Vec3) -> Option<(Point3, f64)> {
    // what a unit vector's components, read in a frame, are off by
    let e = 16.0 * f64::EPSILON;
    let off = |o: Point3, reach: f64| e * (o.to_vec().length() + reach);
    match s {
        Surface::Sphere(s) => {
            let (o, r) = (s.frame().origin(), s.radius().mm());
            Some((o - up * r, off(o, r)))
        }
        Surface::Torus(t) => {
            let (big, small) = (t.major().mm(), t.minor().mm());
            if big <= small {
                return None;
            }
            let f = t.frame();
            let axes: [Vec3; 3] = [f.x().into(), f.y().into(), f.z().into()];
            let [x, y, z] = axes.map(|a| up.dot(a));
            let level = fmath::hypot(x, y);
            let (cos, sin) = if level > 0.0 {
                (x / level, y / level)
            } else {
                (1.0, 0.0)
            };
            let all = fmath::hypot(level, z);
            let low = f.origin()
                - (axes[0] * cos + axes[1] * sin) * (big + small * level / all)
                - axes[2] * (small * z / all);
            let rise = 2.0 * e * (big + 2.0 * small) + off(f.origin(), big + small);
            Some((low, rise))
        }
        _ => None,
    }
}

/// Whether `s` over `uv` may be level (its normal along `frame`'s z) at a height below `floor`: not
/// where each piece of the box that may dip so low has its normals in a cone clear of that
/// direction, pieces being halved up to [`crate::edge_reach::PIECES`] of them.
///
/// # Errors
///
/// A spent budget or a stop.
fn level_below(
    s: &Surface,
    uv: Extent2d,
    frame: &Frame,
    floor: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let up: Vec3 = frame.z().into();
    let foot = frame.origin().to_vec().dot(up);
    let mut left = vec![(uv, false)];
    let mut read = 0;
    while let Some((r, across)) = left.pop() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        read += 1;
        if s.range_along(up, r).is_some_and(|h| h.lo - foot >= floor) {
            continue;
        }
        let clear = s.normal_cone_over(r).is_some_and(|(n, half)| {
            // the angle from the cone's axis to the line along `up`
            let away = fmath::atan2(n.cross(up).length(), n.dot(up).abs());
            away > half
        });
        if clear {
            continue;
        }
        if read >= crate::edge_reach::PIECES {
            return Ok(true);
        }
        let (lo, hi, mid) = (r.min(), r.max(), r.mid());
        let halves = if across {
            [[lo.x, lo.y, hi.x, mid.y], [lo.x, mid.y, hi.x, hi.y]]
        } else {
            [[lo.x, lo.y, mid.x, hi.y], [mid.x, lo.y, hi.x, hi.y]]
        };
        for [x0, y0, x1, y1] in halves {
            match Extent2d::from_bounds(x0, y0, x1, y1) {
                Some(half) => left.push((half, !across)),
                None => return Ok(true),
            }
        }
    }
    Ok(false)
}

/// A segment with its y coordinates negated (the frame turned half about its x axis).
fn mirror_y(s: Segment) -> Segment {
    let m = |p: Point2| Point2::new(p.x, -p.y);
    match s {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense.reversed()),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => Segment::Circle {
            centre: m(centre),
            radius,
            // mirrored with the points; a unit direction's mirror is unit, so this never
            // falls back
            seam: Vec2::new(seam.x, -seam.y).normalized().unwrap_or(seam),
            sense: sense.reversed(),
        },
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::Ellipse {
            centre: m(centre),
            major: Vec2::new(major.x, -major.y),
            ratio,
            start: m(start),
            end: m(end),
            sense: sense.reversed(),
        },
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(m(start), m(c1), m(c2), m(end)),
        other => other,
    }
}

/// Whether boss face `f` keeps inside its footprint's column (module docs): a wall a plane,
/// a cylinder or a NURBS extruded along `up`, or a cone about it, the only wall, narrowing away from the support; any other face a
/// plane square to `up` bounded by walls and such planes alone.
fn inside_column(
    body: &Brep,
    f: FaceId,
    walls: &BTreeSet<FaceId>,
    up: Vec3,
    frame: &Frame,
    reach: f64,
    zone: f64,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    // an angle read within the zone over the footprint's size
    let tilt = zone / reach.max(zone);
    let along = |z: Vec3| z.cross(up).length() <= tilt;
    match face.surface() {
        Surface::Plane(p) => {
            let z: Vec3 = p.frame().z().into();
            if walls.contains(&f) {
                z.dot(up).abs() <= tilt
            } else {
                along(z)
            }
        }
        Surface::Cylinder(c) => walls.contains(&f) && along(c.frame().z().into()),
        // a wall the Boolean makes as a NURBS swept along `up` (an elliptic wall)
        Surface::Nurbs(n) => walls.contains(&f) && swept_along(n, along),
        Surface::Cone(c) => {
            // The one wall of its foot or mouth, all the way round: the feature is on the axis's side
            // of it. Beside other walls it may be on the far side (a tongue left in a slot's end),
            // and then the feature widens where the cone narrows: not told.
            if !walls.contains(&f) || walls.len() > 1 || !along(c.frame().z().into()) {
                return false;
            }
            // narrowing away from the support: its apex on the side of the support's plane the
            // face lies on. The radius only falls from the mouth to there, so no point of the face
            // is farther from the axis than the rim, inside its edges either (a closed exit's
            // vertex is not its deepest point). One that widens at all is not told.
            let height = |p: Point3| (p - frame.origin()).dot(up);
            let far = face
                .uses()
                .map(|u| height(u.start().point()))
                .fold(0.0, |a: f64, h| if h.abs() > a.abs() { h } else { a });
            far.abs() > zone && height(c.pole().point) * far.signum() > 0.0
        }
        _ => false,
    }
}

/// Whether NURBS `n` is swept along a direction `along` accepts: a ruled net
/// ([`scx_nurbs_surface::NurbsSurface::ruling_pairs`], the reading `extrusion_axis` shares),
/// each ruling's two points of one weight and apart along that direction. Every point of it
/// is then a point of its first row's curve moved along the direction, so a wall standing on
/// the rim keeps over the rim. Unlike [`scx_nurbs_surface::NurbsSurface::extrusion_axis`] the
/// rulings need not be one translation, and are compared within the direction's tilt (a
/// Boolean's net carries rounding in its last bits, which the exact test refuses).
fn swept_along(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    mut along: impl FnMut(Vec3) -> bool,
) -> bool {
    let points = n.points();
    let weights = n.weights();
    let at = |(i, j): (usize, usize)| -> Option<(Point3, f64)> {
        let w = weights.map_or(Some(1.0), |w| w.get(i, j).copied())?;
        let p = points.get(i, j)?;
        Some((Point3::new(p[0], p[1], p[2]), w))
    };
    n.ruling_pairs().is_some_and(|pairs| {
        pairs.into_iter().all(|[p, q]| {
            at(p).zip(at(q)).is_some_and(|((a, wa), (b, wb))| {
                let d = b - a;
                let len = d.length();
                wa > 0.0 && (wa - wb).abs() <= 1e-12 * wa && len > 0.0 && along(d * (1.0 / len))
            })
        })
    })
}

/// The cuts' voids ([`opened_void`]), with the changes from the body without the cuts and the
/// body with them (operand 1) to it, and the work spent.
struct Void {
    body: Brep,
    changes: Changes,
    work: u64,
}

/// How far a cut's void is run out past its mouth, in zones: past what two places of one body
/// may lie apart, so no face of the round grazes the void's end. What of the part stands
/// nearer than that over the mouth is left out of it ([`clear_of`]).
const PAST_MOUTH: f64 = 64.0;

/// The voids of the cuts, `without \ body` (`without` being `body` with the cuts filled), each
/// with its mouth moved out of the material by [`PAST_MOUTH`] zones, its walls running on to
/// it, less what else of the part stands in that run. Taking these from the `round` of
/// `without` takes the cuts alone: a void lies inside `without`, and its run past the mouth
/// meets neither `without` nor what the blend added to it. And the void's mouth lies on no
/// support, where the round's contact line would meet its rim in a tangent point (row PF7372).
///
/// `cuts` are the faces of `body` the blind cuts are made of.
///
/// # Errors
///
/// [`InsertError::Kept`] at `support` where a Boolean or the move does not finish.
fn opened_void(
    without: &Brep,
    body: &Brep,
    round: &Round<'_>,
    cuts: &[FaceId],
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Void, InsertError> {
    let since = cx.scratch.charged();
    let refuse = |cause: KeepError| InsertError::Kept {
        face: support,
        cause,
    };
    let void = op(since, without, body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let mouths = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        mouths(&void.body, &void.changes, cuts, &mut walk)
    })?;
    let out = PAST_MOUTH * body.resolution().zone().mm();
    // a ball that hardly stands past the mouth has no wall to trim one moved out, or a sliver of
    // one: its void is run on by taking the mouth away, to the ball's own far side (row PF9820)
    let (whole, on): (Vec<FaceId>, Vec<FaceId>) = mouths
        .iter()
        .partition(|&&m| ball_past(&void.body, m).is_some_and(|t| t <= 2.0 * out));
    let mut spent = 0;
    let (mut moved, mut to) = (None, Changes::default());
    if !whole.is_empty() {
        let next = step(since, cx, |cx| {
            scx_local::delete_picks_alone(&void.body, &whole, cx)
        })
        .map_err(|e| refuse(KeepError::Mouth(e)))?;
        spent += next.report.work;
        to = next.changes;
        moved = Some(next.body);
    }
    if !on.is_empty() || moved.is_none() {
        let on: Vec<FaceId> = on.iter().flat_map(|&m| to.faces.kept(m)).collect();
        let far = scx_local::Motion::Offset(Length::from_mm(out));
        let next = step(since, cx, |cx| {
            // A step of the blend's own, no move that a user asked for.
            let how = scx_local::PastEnd::AsBefore;
            scx_local::move_faces_with(moved.as_ref().unwrap_or(&void.body), &on, far, how, cx)
        })
        .map_err(|e| refuse(KeepError::Mouth(e)))?;
        spent += next.report.work;
        to = reading(since, cx, |budget, cx| {
            then_paid(
                to,
                next.changes,
                &next.body,
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        moved = Some(next.body);
    }
    let moved = moved.unwrap_or_else(|| void.body.clone());
    // perf: SD91: the run is mostly told clear by its boxes, and the same body comes of the
    // Booleans below: they are 0.82G of 1.54G instructions for a hole down a shaft's wall
    let boxes = run_boxes(&void.body, &void.changes, &moved, &to, &mouths, out);
    let clear = boxes.as_ref().is_some_and(|boxes| {
        boxes.iter().all(|(on, held)| {
            without.faces().all(|f| {
                f.id() == *on || f.bounding_box().is_some_and(|b| b.are_disjoint(held, 0.0))
            })
        })
    });
    let boxes: Option<Vec<Extent3d>> = boxes.map(|b| b.into_iter().map(|(_, b)| b).collect());
    // a round's own sheet lies inside `without` where it takes material: only what one adds can
    // stand in the run besides
    let filled = round.adds_in(without, boxes.as_deref(), cx)?;
    let mut open = Void {
        work: void.report.work + spent,
        changes: reading(since, cx, |budget, cx| {
            then_paid(void.changes, to, &moved, &mut Walk::new(budget, cx.stop))
        })?,
        body: moved,
    };
    if clear && !filled {
        return Ok(open);
    }
    let run = op(since, &open.body, &void.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    open.work += run.report.work;
    for part in [(!clear).then_some(without), filled.then_some(round.body)]
        .into_iter()
        .flatten()
    {
        open = noted(
            since,
            cx,
            |cx| clear_of(open, &run.body, part, refuse, cx),
            |v| v.work,
        )?;
    }
    Ok(open)
}

/// The largest sine between two directions read as one in [`open_beside`] and [`beside`].
const SQUARE: f64 = 1e-9;

/// The shortest step [`open_beside`] takes, and the least room it leaves to what is over the mouth, in zones:
/// what is nearer than that to the support or to the fill's top is refused.
const LEAST_STEP: f64 = 4.0;

/// The flat ends, `rise` over the plane through `o` square to `up`, of the `low` part of a cut's run past its
/// mouth: what is left of it beside the part, by the changes `c` of that Boolean, whose tool the part was.
/// `None` where a face of the part stands in the run and doesn't reach its end: moved on, the end would go
/// over a boss's top there, or through what hangs lower. A check for a missed top: one vertex of the face at
/// the end's height is enough for it, so it doesn't prove the whole outline of what hangs over. The meeting
/// with the body at the end of [`open_beside`] tells a solid the run went into. The part's faces `closing`
/// may stand in the run: those of a boss that leans over the mouth and is higher than the run.
///
/// # Errors
///
/// A spent budget and a stop.
fn ends_beside(
    (low, c): (&Brep, &Changes),
    (o, up): (Point3, Vec3),
    rise: f64,
    closing: &BTreeSet<FaceId>,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec<FaceId>>, InsertError> {
    let zone = low.resolution().zone().mm();
    let mut ends = Vec::new();
    for g in low.faces_by(|n| walk.pay(n as u64))? {
        if let Surface::Plane(p) = g.surface()
            && Vec3::from(p.frame().z()).cross(up).length() <= SQUARE
            && ((p.frame().origin() - o).dot(up) - rise).abs() <= zone
        {
            ends.push(g.id());
            continue;
        }
        let origins = c.faces.origins(g.id()).map_or(&[][..], |os| os.as_slice());
        walk.steps(origins.len())?;
        let of_part = |o: &Origin| {
            matches!(o, Origin::Operand(op, e) if op.raw() == 1
                && !matches!(e, Entity::Face(f) if closing.contains(f)))
        };
        if origins.is_empty() || !origins.iter().all(of_part) {
            continue;
        }
        // one that does has an edge on the end
        pay_range(g, walk)?;
        let ends_there = |p: Point3| (p - o).dot(up) >= rise - zone;
        if !g.uses().any(|u| ends_there(u.start().point()))
            && range_from(g, up, o).is_none_or(|r| r.hi > zone / 2.0)
        {
            return Ok(None);
        }
    }
    Ok(Some(ends))
}

/// The frame of a plane's face.
fn plane(g: &scx_brep::Face<'_>) -> Option<Frame> {
    match g.surface() {
        Surface::Plane(p) => Some(*p.frame()),
        _ => None,
    }
}

/// Whether face `g` of `body` lies in the plane of a boss's foot, through `o` square to `up`: its `support`, or the
/// boss's own underside over the mouth.
fn at_foot(body: &Brep, (support, o, up): (FaceId, Point3, Vec3), zone: f64, g: FaceId) -> bool {
    g == support
        || body.face(g).as_ref().and_then(plane).is_some_and(|at| {
            Vec3::from(at.z()).cross(up).length() <= SQUARE
                && (at.origin() - o).dot(up).abs() <= zone
        })
}

/// Whether face `g` of a boss on `foot` ([`at_foot`]) slopes, looks `up` and does not start at the foot: a roof over a part
/// of it.
///
/// # Errors
///
/// A spent budget and a stop.
fn is_roof(
    body: &Brep,
    foot: (FaceId, Point3, Vec3),
    zone: f64,
    g: FaceId,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    let (_, _, up) = foot;
    let Some(face) = body.face(g) else {
        return Ok(false);
    };
    let level = |at: Frame| Vec3::from(at.z()).cross(up).length() <= SQUARE;
    // whether it looks up somewhere
    let slopes = match face.surface() {
        Surface::Plane(_) => {
            !plane(&face).is_some_and(level)
                && crate::runout::outward(body, g).is_some_and(|n| n.dot(up) > SQUARE)
        }
        Surface::Cone(c) => {
            let z = Vec3::from(c.frame().z());
            z.cross(up).length() - c.slope_along_z() * z.dot(up) > SQUARE
        }
        s => !runs_along(s, up, SQUARE),
    };
    if !slopes {
        return Ok(false);
    }
    for u in face.uses() {
        for fin in u.edge().fins() {
            walk.step()?;
            if fin.face != g && at_foot(body, foot, zone, fin.face) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether a boss of `body` ends in the `run` of a cut under the fill of the `round`: one lower than the fill there,
/// with a flat, a slanting or a round top. The fill lies on it, and how its walls go on through that is not
/// told. Each solid there is asked by itself, and of one that stands out of the fill in part each roof
/// ([`is_roof`]). One of walls from the foot alone leans out of the run's side or has a
/// slope for its top: it ends under the fill where an upper end of those walls lies in the `round`, over the
/// mouth or beside it, and one that leans out of the fill has them all above it. The foot lies on `support`, or
/// on the boss's own underside in its plane, which goes through `o` square to `up`. A wall with no corner above the
/// foot has no such end to ask, and counts as ending there.
///
/// # Errors
///
/// Those of a Boolean, and within them a spent budget and a stop.
fn buried(
    since: u64,
    (run, body, round): (&Brep, &Brep, &Brep),
    (support, o, up): (FaceId, Point3, Vec3),
    cx: &mut Cx<'_>,
) -> Result<Result<bool, InsertError>, BooleanError> {
    let zone = body.resolution().zone().mm();
    let met = op(since, run, body, BooleanOp::Intersect, cx)?;
    let out = op(since, &met.body, round, BooleanOp::Subtract, cx)?;
    let level = |g: FaceId| at_foot(body, (support, o, up), zone, g);
    // the upper ends of the walls there, or `None` where a face is there that does not start at the foot, or
    // comes down to it again with no corner above, as a round wall lying on the plate does
    let tops = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        let mut of: BTreeMap<scx_brep::RegionId, Vec<FaceId>> = BTreeMap::new();
        for face in met.body.faces() {
            walk.step()?;
            for r in solids(face) {
                of.entry(r).or_default().push(face.id());
            }
        }
        // the faces there that are the body's own, by its names
        let mut own: BTreeMap<FaceId, FaceId> = BTreeMap::new();
        for (made, from) in &met.changes.faces.created {
            walk.step()?;
            let of_body = from.iter().find_map(|o| match *o {
                Origin::Operand(op, Entity::Face(g)) if op.raw() == 1 => Some(g),
                _ => None,
            });
            own.extend(of_body.map(|g| (*made, g)));
        }
        let off_the_foot = |v: scx_brep::Vertex<'_>| (v.point() - o).dot(up).abs() > zone;
        let mut tops = (BTreeSet::new(), BTreeSet::new(), Vec::new());
        for faces in of.values() {
            if !solids_of(&out.body, faces, &out.changes, &mut walk)?.is_empty() {
                // what stands out of the fill does not tell of a low roof beside it: that is asked by its upper end
                for &g in faces.iter().filter_map(|g| own.get(g)) {
                    walk.step()?;
                    if !is_roof(body, (support, o, up), zone, g, &mut walk)? {
                        continue;
                    }
                    let Some(top) = height_of(body, &[g], (o, up), &mut walk)? else {
                        return Ok(None);
                    };
                    let mut at_a_corner = false;
                    for u in body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                        walk.step()?;
                        let ends = [u.edge().start(), u.edge().end()];
                        let upper = ends.map(|v| (v.point() - o).dot(up) >= top - zone);
                        at_a_corner |= upper != [false, false];
                        let there = ends.iter().zip(upper).filter(|(_, t)| *t);
                        tops.0.extend(there.map(|(v, _)| v.id()));
                        if upper == [true, true] {
                            tops.1.insert(u.edge().id());
                        }
                    }
                    // a round end's upper end is a point of its rim, and no corner
                    if !at_a_corner {
                        tops.2.push((g, top));
                    }
                }
                continue;
            }
            for &g in faces.iter().filter_map(|g| own.get(g)) {
                walk.step()?;
                let mut from_the_foot = level(g);
                let mut ends_above = from_the_foot;
                for u in body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                    walk.step()?;
                    from_the_foot |= u.edge().fins().any(|fin| fin.face != g && level(fin.face));
                    let ends = [u.edge().start(), u.edge().end()];
                    ends_above |= ends.iter().any(|v| off_the_foot(*v));
                    tops.0
                        .extend(ends.iter().filter(|v| off_the_foot(**v)).map(|v| v.id()));
                    if ends.iter().all(|v| off_the_foot(*v)) {
                        tops.1.insert(u.edge().id());
                    }
                }
                if !from_the_foot || !ends_above {
                    return Ok(None);
                }
            }
        }
        Ok(Some(tops))
    });
    let (corners, ridges, rims) = match tops {
        Ok(Some(tops)) => tops,
        Ok(None) => return Ok(Ok(true)),
        Err(e) => return Ok(Err(e)),
    };
    if corners.is_empty() && rims.is_empty() {
        return Ok(Ok(false));
    }
    let bare = op(since, body, round, BooleanOp::Subtract, cx)?;
    Ok(reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        walk.steps(corners.len() + ridges.len())?;
        let whole = |e: scx_brep::EdgeId| {
            let ends = |b: &Brep| b.edge(e).map(scx_brep::Edge::ends);
            ends(&bare.body).is_some() && ends(&bare.body) == ends(body)
        };
        if corners.iter().any(|&v| bare.body.vertex(v).is_none())
            || ridges.iter().any(|&e| !whole(e))
        {
            return Ok(true);
        }
        for (g, top) in rims {
            let left: Vec<FaceId> = faces_left(&[g], &bare.changes, &mut walk)?
                .into_iter()
                .collect();
            let high = height_of(&bare.body, &left, (o, up), &mut walk)?;
            if high.is_none_or(|high| high < top - zone) {
                return Ok(true);
            }
        }
        Ok(false)
    }))
}

/// What of the round the cut of `f` opens where a boss stands across its mouth ([`beside`]): its void
/// `without \ body`, the part of the mouth the boss leaves open moved out past the `fill`'s height over the
/// support, the walls running on to it, less what of the body stands there. Beside a boss that leans, its
/// ends and its faces on the boss's tops too: none of them is to show in the round less the run. `round` is the
/// blend of `without`: such a boss is to stand out of it over the mouth, whatever its top is ([`buried`]).
///
/// # Errors
///
/// [`InsertError::Kept`] where a Boolean or the move does not finish, where the body hangs over
/// the mouth, lower than the fill, or where a boss or that is within [`LEAST_STEP`] of the support or the
/// fill's top.
fn open_beside(
    body: &Brep,
    [without, round]: [&Brep; 2],
    fill: f64,
    (f, cuts): (&Feature, &BTreeSet<FaceId>),
    cx: &mut Cx<'_>,
) -> Result<(Void, Vec<FaceId>), InsertError> {
    let since = cx.scratch.charged();
    let refuse = |cause: KeepError| InsertError::Kept {
        face: f.support,
        cause,
    };
    let not_told = || {
        refuse(KeepError::SidesNotTold {
            support: f.support,
            sides: f.faces.clone(),
        })
    };
    let (Some(up), Some(o)) = (
        crate::runout::outward(body, f.support),
        body.face(f.support)
            .and_then(|s| s.uses().map(|u| u.start().point()).next()),
    ) else {
        return Err(not_told());
    };
    let in_the_way = || match f.beside {
        Some(Mouth::Under(edge)) => refuse(KeepError::SealedCut {
            edge,
            cut: f.faces.clone(),
        }),
        _ => not_told(),
    };
    let zone = body.resolution().zone().mm();
    let out = PAST_MOUTH * zone;
    let void = op(since, without, body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    // the other cuts' voids are not this one's to take
    let (own, others) = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        let own = mouths(&void.body, &void.changes, &f.faces, &mut walk)?;
        walk.steps(own.len())?;
        let sides = own.iter().filter_map(|&m| void.body.face(m));
        let held = sides.flat_map(solids).collect();
        let others = apart_from(&void.body, &held, &mut walk)?;
        Ok((own, others))
    })?;
    let cut = less_solids(since, &void.body, &others, cx)?.ok_or_else(not_told)?;
    // the mouths on the support alone: the cut's other ends stay where they are
    let on = reading(since, cx, |budget, cx| {
        Walk::new(budget, cx.stop).steps(own.len())?;
        let flat = own.into_iter().filter(|&m| {
            cut.face(m).as_ref().and_then(plane).is_some_and(|m| {
                (m.origin() - o).dot(up).abs() <= zone
                    && Vec3::from(m.z()).cross(up).length() <= SQUARE
            })
        });
        Ok(flat.collect::<Vec<FaceId>>())
    })?;
    if on.is_empty() {
        return Err(not_told());
    }
    // first a step out that every boss is higher than, and that ends below all that hangs over the mouth:
    // there its end has the boss's outline cut out of it, and what that end sweeps on its way up lies beside
    // the boss, never over it. Its end then goes past the fill, but not up to what hangs above that. Both
    // are parts of the lengths there, so that no thin plate is left on a large part, and neither goes past
    // half way to what is there, however thin the boss is
    let read = reading(since, cx, |budget, cx| {
        // the pair: the boss's own tops and lips count
        let mut walk = Walk::new(budget, cx.stop);
        walk.steps(f.faces.len())?;
        let own: BTreeSet<FaceId> = f.faces.iter().copied().collect();
        let Some(x) = up.normalized().map(|u| Vec3::from(u.any_perp())) else {
            return Ok(None);
        };
        stands_over(body, f.support, [x, up], (&own, cuts), &mut walk)
    })?;
    // what is not read may stand anywhere: a short step, whose end tells what it met
    let part = if read.is_some() { fill / 8.0 } else { 0.0 };
    let found = read.map_or_else(Vec::new, |r| r.found);
    let low = found
        .iter()
        .map(|&(l, _)| l / 2.0)
        .fold(part.max(out), f64::min);
    let above = found.iter().filter(|&&(l, looks_up)| !looks_up && l > fill);
    let past = above
        .map(|&(l, _)| (l - fill) / 2.0)
        .fold(part.max(2.0 * out), f64::min);
    let least = LEAST_STEP * zone;
    if low < least || past < least {
        return Err(in_the_way());
    }
    // a wall that leans is not run on: the cut goes up in one step, past the fill and over the boss too, and
    // not to its top there. Whether fill lies on that top is told by the round, which then shows it
    let over = found.iter().filter(|&&(l, _)| f.leans && l > fill);
    let past = over.map(|&(l, _)| (l - fill) / 2.0).fold(past, f64::min);
    if past < least {
        return Err(in_the_way());
    }
    let end = fill.max(0.0) + past;
    let rise = if f.leans { end } else { low };
    let run = |from: &Brep, ends: &[FaceId], by: f64, cx: &mut Cx<'_>| {
        let far = scx_local::Motion::Offset(Length::from_mm(by));
        // A step of the blend's own, no move that a user asked for.
        let how = scx_local::PastEnd::AsBefore;
        step(since, cx, |cx| {
            scx_local::move_faces_with(from, ends, far, how, cx)
        })
        .map_err(|e| refuse(KeepError::Mouth(e)))
    };
    let first = run(&cut, &on, rise, cx)?;
    let low = op(since, &first.body, body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let own_faces: BTreeSet<FaceId> = f.faces.iter().copied().collect();
    let none = BTreeSet::new();
    let ends = reading(since, cx, |budget, cx| {
        ends_beside(
            (&low.body, &low.changes),
            (o, up),
            rise,
            if f.leans { &own_faces } else { &none },
            &mut Walk::new(budget, cx.stop),
        )
    })?;
    let Some(ends) = ends else {
        return Err(in_the_way());
    };
    if f.leans {
        // the boss may close the run above, but not a pocket with no other way out
        let closed = !f.open
            && reading(since, cx, |budget, cx| {
                let mut walk = Walk::new(budget, cx.stop);
                walk.steps(low.body.regions().len() + ends.len())?;
                let held: BTreeSet<_> = (ends.iter().filter_map(|&g| low.body.face(g)))
                    .flat_map(solids)
                    .collect();
                Ok(!apart_from(&low.body, &held, &mut walk)?.is_empty())
            })?;
        if closed {
            return Err(in_the_way());
        }
        if buried(since, (&first.body, body, round), (f.support, o, up), cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))??
        {
            return Err(in_the_way());
        }
        let tops = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            walk.steps(f.faces.len() + low.changes.faces.created.len())?;
            let flat = |g: FaceId| {
                body.face(g).as_ref().and_then(plane).is_some_and(|at| {
                    Vec3::from(at.z()).cross(up).length() <= SQUARE
                        && crate::runout::outward(body, g).is_some_and(|n| n.dot(up) > 0.0)
                })
            };
            let tops: Vec<FaceId> = f.faces.iter().copied().filter(|&g| flat(g)).collect();
            Ok(from_tool(&low.changes, &tops))
        })?;
        return Ok((
            Void {
                work: void.report.work + first.report.work + low.report.work,
                changes: Changes::default(),
                body: low.body,
            },
            ends.into_iter().chain(tops).collect(),
        ));
    }
    if ends.is_empty() {
        return Err(not_told());
    }
    let open = run(&low.body, &ends, end - rise, cx)?;
    // what of the body stands in the way hangs over the mouth: how far the cut goes up is not told
    let met = op(since, &open.body, body, BooleanOp::Intersect, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    if solids_in(since, &met.body, cx)? > 0 {
        return Err(in_the_way());
    }
    Ok((
        Void {
            work: void.report.work
                + first.report.work
                + low.report.work
                + open.report.work
                + met.report.work,
            changes: Changes::default(),
            body: open.body,
        },
        Vec::new(),
    ))
}

/// For each of the `mouths` of `void` moved out in `moved`, the face of the part it lies on and
/// a box that holds the whole run between the two, off which that face's own surface keeps.
/// `None` where one is not told so.
///
/// The run is bounded by the mouth, the mouth moved, and the strips of the walls between them. On
/// a plane, a cylinder or a cone a point of a strip lies on a ruling, which ends in the strip's
/// own edge: on the one rim or the other, or on an edge between two walls, here straight from
/// rim to rim. So the box of the two mouths, being convex, holds the strips and what they bound. A
/// plane, or a cylinder the part is inside of, is left once by a ruling going out, so the
/// strips, and with them the run, lie outside it.
///
/// A ball's run has no rulings: it is what of the ball lies past the mouth's surface, no farther
/// off it than `h`: the ball's own end ([`ball_past`]) up to twice `out`, where the ball is taken
/// whole, and `out` above that, where the mouth is moved. The solid under the
/// surface is convex, and the ball's centre lies in it or `d` outside it, a zone at most. Move a
/// point of the run by `d` towards the centre. If that crosses the surface, it does so in the ball,
/// so in the mouth. If not, the point is now `r - d` from the centre at most, and so its nearest
/// place on the surface from the centre's: that place is within `r` of the centre, in the mouth
/// too, and within `d` of the nearest place of the point not moved. So the run keeps within
/// `h + d` of the mouth: `h` and a zone, and a second zone is for where the mouth's rim is drawn.
fn run_boxes(
    void: &Brep,
    from: &Changes,
    moved: &Brep,
    to: &Changes,
    mouths: &[FaceId],
    out: f64,
) -> Option<Vec<(FaceId, Extent3d)>> {
    mouths
        .iter()
        .map(|&m| {
            // a face of the part keeps its id in the void, a piece split off it names it
            let on = match from.faces.origins(m) {
                None => from
                    .faces
                    .split
                    .iter()
                    .find(|s| s.pieces.contains(&m))
                    .map_or(m, |s| s.from),
                Some(os) => os.iter().find_map(|o| match *o {
                    Origin::Face(f) => Some(f),
                    Origin::Operand(op, Entity::Face(f)) if op.raw() == 0 => Some(f),
                    _ => None,
                })?,
            };
            let old = void.face(m)?;
            if let Some(past) = ball_past(void, m) {
                let height = if past <= 2.0 * out { past } else { out };
                let held = old
                    .bounding_box()?
                    .expanded(height + 2.0 * void.resolution().zone().mm());
                return Some((on, held?));
            }
            let mut now = to.faces.kept(m).into_iter().filter_map(|f| moved.face(f));
            let (Some(new), None) = (now.next(), now.next()) else {
                return None;
            };
            let out = match (old.surface(), new.surface()) {
                (Surface::Plane(_), Surface::Plane(_)) => true,
                (Surface::Cylinder(a), Surface::Cylinder(b)) => b.radius().mm() > a.radius().mm(),
                _ => false,
            };
            if !out || old.uses().count() != new.uses().count() {
                return None;
            }
            let rim: BTreeSet<_> = new.uses().map(|u| u.edge().id()).collect();
            let ends: BTreeSet<_> = new.uses().map(|u| u.start().id()).collect();
            for wall in rim
                .iter()
                .filter_map(|&e| moved.edge(e))
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|&f| f != new.id())
            {
                let wall = moved.face(wall)?;
                let ruled = matches!(
                    wall.surface(),
                    Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
                );
                let straight = wall
                    .uses()
                    .filter(|u| !rim.contains(&u.edge().id()))
                    .filter(|u| ends.contains(&u.start().id()) || ends.contains(&u.end().id()))
                    .all(|u| {
                        matches!(
                            u.edge().shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        )
                    });
                if !ruled || !straight {
                    return None;
                }
            }
            Some((on, old.bounding_box()?.union(new.bounding_box()?)))
        })
        .collect()
}

/// How far past the mouth `m` of `void` the one ball round it goes, at most: its whole rim is that
/// ball's, and the ball's centre is proved on the void's side of the mouth, a plane or a cylinder
/// the void is inside of, or within the zone past it. `None` for any other mouth, and where the
/// numbers do not tell it (a cylinder's origin far down its axis).
fn ball_past(void: &Brep, m: FaceId) -> Option<f64> {
    let mouth = void.face(m)?;
    let mut ball: Option<(Point3, f64)> = None;
    for u in mouth.uses() {
        for f in u.edge().fins().map(|f| f.face).filter(|&f| f != m) {
            let Surface::Sphere(s) = void.face(f)?.surface() else {
                return None;
            };
            let is = (s.frame().origin(), s.radius().mm());
            if *ball.get_or_insert(is) != is {
                return None;
            }
        }
    }
    let (centre, r) = ball?;
    let up = match mouth.surface() {
        Surface::Plane(_) => {
            let p = scx_bodyq::outward_plane(void, m).ok()?;
            over_plane(centre, p.point, p.outward)
        }
        Surface::Cylinder(_) => {
            let c = scx_bodyq::cylinder_face(void, m).ok()?;
            if !c.material_toward_axis {
                return None;
            }
            over_cylinder(centre, c.axis_point, c.axis, c.radius.mm())
        }
        _ => return None,
    };
    let past = (up + Ivl::from(r)).hi;
    (up.hi <= void.resolution().zone().mm() && past.is_finite()).then_some(past)
}

/// The way from `b` to `a`, enclosed.
fn from_to(b: Point3, a: Point3) -> [Ivl; 3] {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(a, b))
}

fn squares([x, y, z]: [Ivl; 3]) -> Ivl {
    x.square() + y.square() + z.square()
}

/// How far `p` stands off the plane through `on` on the side `n` points to, enclosed, whatever
/// rounding left of `n`'s length.
fn over_plane(p: Point3, on: Point3, n: Vec3) -> Ivl {
    let ([x, y, z], n) = (from_to(on, p), [n.x, n.y, n.z].map(Ivl::from));
    (x * n[0] + y * n[1] + z * n[2]) / squares(n).sqrt()
}

/// How far `p` stands outside the cylinder of radius `r` about the axis through `on` along `z`,
/// enclosed, as [`over_plane`]. The axis may be given from a point of it far off: the enclosure is then
/// wide, where one rounded difference would only be wrong.
fn over_cylinder(p: Point3, on: Point3, z: Vec3, r: f64) -> Ivl {
    let ([a, b, c], z) = (from_to(on, p), [z.x, z.y, z.z].map(Ivl::from));
    let across = [
        b * z[2] - c * z[1],
        c * z[0] - a * z[2],
        a * z[1] - b * z[0],
    ];
    (squares(across) / squares(z)).sqrt() - Ivl::from(r)
}

/// The mouths of the voids `void` = `without \ body` (`c` its changes) of the cuts whose faces in
/// `body` (operand 1) are `cuts`: of each piece one of those faces bounds, the faces that come
/// from `without` alone. `void` lies inside `without`, so such a face is a place of `without`'s
/// own boundary the cut opens, its outside the air there; a piece of another feature's void (a
/// through cut's plug) is not run out.
///
/// # Errors
///
/// A spent budget and a stop.
fn mouths(
    void: &Brep,
    c: &Changes,
    cuts: &[FaceId],
    walk: &mut Walk<'_>,
) -> Result<Vec<FaceId>, InsertError> {
    walk.steps(cuts.len())?;
    let cuts: BTreeSet<FaceId> = cuts.iter().copied().collect();
    let mut held = BTreeSet::new();
    // the faces that come from `without` alone, each with its piece
    let mut open = Vec::new();
    for f in void.faces_by(|n| walk.pay(n as u64))? {
        let (mut of_cut, mut of_body) = (false, false);
        for o in c.faces.origins(f.id()).into_iter().flatten() {
            walk.step()?;
            if let Origin::Operand(op, e) = *o
                && op.raw() == 1
            {
                of_body = true;
                of_cut |= matches!(e, Entity::Face(f) if cuts.contains(&f));
            }
        }
        let inside = solids(f).next();
        if of_cut {
            held.extend(inside);
        }
        if !of_body && let Some(r) = inside {
            open.push((f.id(), r));
        }
    }
    walk.steps(open.len())?;
    open.retain(|(_, r)| held.contains(r));
    Ok(open.into_iter().map(|(f, _)| f).collect())
}

/// `open` less what of `part` stands in its `run` past the mouths, by the Boolean, so exactly: a
/// shelf over the mouth nearer than the run is long, another solid, a wall beside a mouth the
/// cut's walls lean towards.
fn clear_of(
    open: Void,
    run: &Brep,
    part: &Brep,
    refuse: impl Fn(KeepError) -> InsertError,
    cx: &mut Cx<'_>,
) -> Result<Void, InsertError> {
    let since = cx.scratch.charged();
    let met = op(since, run, part, BooleanOp::Intersect, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let work = open.work + met.report.work;
    if solids_in(since, &met.body, cx)? == 0 {
        return Ok(Void { work, ..open });
    }
    let less = op(since, &open.body, &met.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    // the faces the part leaves on it are no face of a cut
    let changes = reading(since, cx, |budget, cx| {
        let walk = &mut Walk::new(budget, cx.stop);
        let left = tool_is_new(less.changes, walk)?;
        then_paid(open.changes, left, &less.body, walk)
    })?;
    Ok(Void {
        work: work + less.report.work,
        changes,
        body: less.body,
    })
}

/// The round of a body and what made it.
struct Round<'a> {
    body: &'a Brep,
    asks: &'a [BlendAsk],
    made: &'a [MadeFace],
    corners: &'a [crate::MadeCorner],
}

impl Round<'_> {
    /// Whether what the round adds to `without`, the body it was made on, may stand in `run`: a
    /// face made on an edge of it that is not convex, or a corner's fill, whose box meets one of
    /// `run`, the boxes that hold it (`None`: not known, so any may).
    ///
    /// # Errors
    ///
    /// A spent budget and a stop, from reading an edge.
    fn adds_in(
        &self,
        without: &Brep,
        run: Option<&[Extent3d]>,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let near = |f: FaceId| {
            let b = self.body.face(f).and_then(scx_brep::Face::bounding_box);
            b.zip(run)
                .is_none_or(|(b, run)| run.iter().any(|w| !b.are_disjoint(w, 0.0)))
        };
        if crate::made_corner::fill_faces(self.corners).any(near) {
            return Ok(true);
        }
        let mut budget = cx.budget();
        for m in self.made.iter().filter(|m| near(m.face)) {
            let size = self.asks.get(m.ask).map_or(0.0, |a| a.size.scale().mm());
            let bend = crate::plan::character(without, m.edge, size, &mut budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if !matches!(bend, Character::Sharp(Bend::Convex)) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// When what the deletion filled of a cut is taken away by itself: each cut has one time or none.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Plug {
    /// Before the prisms: a cut that goes out past its own, or past its bore's other mouth's.
    Before,
    /// After them: a cut another's prism opens ([`open_into_others`]).
    After,
}

impl Feature {
    /// When its plug is taken away; `None` for a boss and where a prism takes it.
    fn plug(&self) -> Option<Plug> {
        let t = self.through.as_ref()?;
        if t.opened.is_some() && t.crossing.is_none() {
            Some(Plug::After)
        } else {
            t.undercut.then_some(Plug::Before)
        }
    }
}

/// `at` less what the deletion filled of the cuts whose [`Plug`] is taken away at `time`, or `None`
/// where there is none. A request that holds both kinds takes each one's alone.
fn less_filled(
    body: &Brep,
    without: &Brep,
    at: &Brep,
    kept: &Kept,
    time: Plug,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, u64)>, InsertError> {
    let since = cx.scratch.charged();
    let Some(face) = kept
        .features
        .iter()
        .find(|f| f.plug() == Some(time))
        .map(|f| f.support)
    else {
        return Ok(None);
    };
    let refuse = |cause: KeepError| InsertError::Kept { face, cause };
    // one that goes at the other time, or with its bore's other mouth, is not this one's to take
    let other = |f: &Feature| match f.plug() {
        Some(t) => t != time,
        None => f.through.as_ref().is_some_and(|t| t.opened.is_some()),
    };
    // a bored boss's bores are filled in it too, which the body without it does not tell
    let bored = |f: &Feature| {
        f.plug() == Some(time) && f.through.as_ref().is_some_and(|t| t.base != f.support)
    };
    let healed = if kept.features.iter().any(|f| other(f) || bored(f)) {
        let cuts: Vec<FaceId> = kept
            .features
            .iter()
            .filter(|f| f.column.is_none() && !other(f))
            .filter(|f| time == Plug::Before || f.plug() == Some(time))
            .flat_map(|f| f.faces.clone())
            .collect();
        let healed = step(since, cx, |cx| {
            scx_local::delete_picks_alone(body, &cuts, cx)
        })
        .map_err(|e| refuse(KeepError::Delete(e)))?;
        Some(healed.body)
    } else {
        None
    };
    // perf: two Booleans more, only for such cuts
    let filled = op(
        since,
        healed.as_ref().unwrap_or(without),
        body,
        BooleanOp::Subtract,
        cx,
    )
    .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let step = op(since, at, &filled.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let work = filled.report.work + step.report.work;
    let mapped = reading(since, cx, |budget, cx| {
        tool_is_new(step.changes, &mut Walk::new(budget, cx.stop))
    })?;
    Ok(Some((step.body, mapped, work)))
}

/// What of `body` lies outside `bare`, the body without its features, and the support of the first cut that
/// something may stand out of (row `PF12377`: a peg in a hole, taller than the hole is deep). `None` where the
/// faces of every cut are told to keep behind its mouths, and where `body` has nothing outside `bare`. A
/// cut's faces are those of all that stands in it, so filling the cut takes the peg away with it; the part of
/// it inside the mouth is the cut's plug, which the cut leaves alone. The bosses are in it too, whole: which of
/// its solids is a boss alone and which has a peg grown to it is not told, nor asked.
///
/// # Errors
///
/// [`InsertError::Kept`] where the Boolean does not finish; a spent budget and a stop.
fn standing_out(
    since: u64,
    body: &Brep,
    bare: &Brep,
    kept: &Kept,
    cx: &mut Cx<'_>,
) -> Result<Option<(Kit, FaceId)>, InsertError> {
    let first = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        // a cut with a boss across its mouth has put back all that stood in it with the boss
        let alone = |f: &&Feature| f.column.is_none() && f.beside.is_none();
        for f in kept.features.iter().filter(alone) {
            if !keeps_behind(body, f, &mut walk)? {
                return Ok(Some(f.support));
            }
        }
        Ok(None)
    })?;
    let Some(support) = first else {
        return Ok(None);
    };
    // perf: PF12377: a Boolean where a face of a cut is not told to keep behind its mouths, and one more
    // where something does stand out; a third where that comes near a blend that takes material away
    let out = op(since, body, bare, BooleanOp::Subtract, cx).map_err(|e| InsertError::Kept {
        face: support,
        cause: KeepError::Boolean(e),
    })?;
    if solids_in(since, &out.body, cx)? == 0 {
        return Ok(None);
    }
    let out = Kit {
        body: out.body,
        changes: out.changes,
    };
    Ok(Some((out, support)))
}

/// `changes`, `made` and `corners` carried over the union `step` of what they are of and `out`, a part of
/// `body` put back, that made `after`; `live` as in [`Kit::stands_for`]. Every entry and origin is paid for
/// before it is read, each time that is, `walk`'s stop polled among them.
///
/// # Errors
///
/// A spent budget and a stop.
fn joined(
    of: (Changes, &mut Vec<MadeFace>, &mut [crate::MadeCorner]),
    (step, after): (Changes, &Brep),
    (out, body): (&Kit, &Brep),
    live: impl Fn(Entity) -> Origin,
    walk: &mut Walk<'_>,
) -> Result<Changes, InsertError> {
    let named = |e: Entity, pay: &mut dyn FnMut(usize) -> Result<(), InsertError>| {
        for _ in 0..out.named(e).map_or(1, |os| os.as_slice().len()) {
            pay(1)?;
        }
        Ok(out.stands_for(body, e, &live))
    };
    carried_over(of, (step, after), named, walk)
}

/// `changes`, `made` and `corners` carried over the Boolean `step` that made `after`, each entity of its tool
/// standing for what `named` gives, which pays for what it reads; the rest paid for as in [`joined`].
///
/// # Errors
///
/// A spent budget and a stop.
fn carried_over(
    (changes, made, corners): (Changes, &mut Vec<MadeFace>, &mut [crate::MadeCorner]),
    (step, after): (Changes, &Brep),
    named: impl Fn(
        Entity,
        &mut dyn FnMut(usize) -> Result<(), InsertError>,
    ) -> Result<Vec<Origin>, InsertError>,
    walk: &mut Walk<'_>,
) -> Result<Changes, InsertError> {
    let mapped = step.map_operand_origins_by(
        |op, e, pay| {
            if op.raw() == 1 {
                named(e, pay)
            } else {
                Ok(Vec::new())
            }
        },
        |n| walk.steps(n),
    )?;
    carry_made_by(made, corners, &mapped, after, &mut |n| walk.steps(n))?;
    changes.then_by(mapped, after, |o| o, |n| walk.steps(n))
}

/// `first` and then `next`, which made `after`, every entry and origin paid for before it is read.
///
/// # Errors
///
/// A spent budget and a stop.
fn then_paid(
    first: Changes,
    next: Changes,
    after: &Brep,
    walk: &mut Walk<'_>,
) -> Result<Changes, InsertError> {
    first.then_by(next, after, |o| o, |n| walk.steps(n))
}

/// A Boolean's changes with all that its tool gave named as new, paid for as in [`then_paid`].
///
/// # Errors
///
/// A spent budget and a stop.
fn tool_is_new(step: Changes, walk: &mut Walk<'_>) -> Result<Changes, InsertError> {
    step.map_operand_origins_by(
        |_, _, pay| {
            pay(1)?;
            Ok(vec![Origin::Free])
        },
        |n| walk.steps(n),
    )
}

/// The solid regions of `body` in id order. Each slot of its table is paid for before it is read, freed ones too.
///
/// # Errors
///
/// A spent budget and a stop.
fn solid_regions(body: &Brep, walk: &mut Walk<'_>) -> Result<Vec<scx_brep::RegionId>, InsertError> {
    let mut solid = Vec::new();
    for slot in 0..u32::try_from(body.region_slots()).unwrap_or(u32::MAX) {
        walk.step()?;
        let region = body.region(scx_brep::RegionId::from_raw(slot));
        solid.extend(region.filter(|r| r.is_solid()).map(scx_brep::Region::id));
    }
    Ok(solid)
}

/// How many solids `body` has ([`solid_regions`]).
///
/// # Errors
///
/// A spent budget and a stop.
fn solids_in(since: u64, body: &Brep, cx: &mut Cx<'_>) -> Result<usize, InsertError> {
    reading(since, cx, |budget, cx| {
        Ok(solid_regions(body, &mut Walk::new(budget, cx.stop))?.len())
    })
}

/// The solid region `held` of `within` as a body of its own, as [`crate::carry_on::piece`] gives it, all it reads
/// paid for.
///
/// # Errors
///
/// As there; a spent budget and a stop.
fn piece_paid(
    within: &Brep,
    held: scx_brep::RegionId,
    walk: &mut Walk<'_>,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let solid = solid_regions(within, walk)?;
    walk.steps(solid.len())?;
    if !solid.contains(&held) {
        return Ok(None);
    }
    let others: Vec<_> = solid.into_iter().filter(|&r| r != held).collect();
    crate::carry_on::without(within, &others, &mut |n| walk.steps(n), cx)
}

/// `within` less its solid regions `others` ([`crate::carry_on::without`]), all it reads paid for.
///
/// # Errors
///
/// As there; a spent budget and a stop.
fn less_solids(
    since: u64,
    within: &Brep,
    others: &[scx_brep::RegionId],
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        crate::carry_on::without(within, others, &mut |n| walk.steps(n), cx)
    })
}

/// The box of `face`, grown (`whole`) or its surface's own, all that a first read of it goes through paid for
/// before.
///
/// # Errors
///
/// A spent budget and a stop.
fn paid_box(
    face: scx_brep::Face<'_>,
    whole: bool,
    walk: &mut Walk<'_>,
) -> Result<Option<Extent3d>, InsertError> {
    for _ in face.uses() {
        walk.step()?;
    }
    if let Some(over) = face.uv_box_by(|n| walk.pay(n))? {
        let work = face.surface().box_work(over);
        if work > 0 {
            walk.pay(work as u64)?;
        }
    }
    Ok(if whole {
        face.bounding_box()
    } else {
        face.surface_box()
    })
}

/// The first of the faces `taking` of `at`, each made by a blend that takes material away, that is not told to
/// keep clear of `out`, box against box.
///
/// # Errors
///
/// A spent budget and a stop.
fn reached_by(
    at: &Brep,
    taking: &[FaceId],
    out: &Brep,
    walk: &mut Walk<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let mut rounds = Vec::new();
    for &f in taking {
        walk.step()?;
        let of = match at.face(f) {
            Some(face) => paid_box(face, true, walk)?,
            None => None,
        };
        rounds.push((f, of));
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    for f in out.faces_by(|n| walk.pay(n as u64))? {
        let held = [paid_box(f, true, walk)?];
        for one in &rounds {
            walk.step()?;
            if let Some(face) = not_clear(&held, core::slice::from_ref(one)) {
                return Ok(Some(face));
            }
        }
    }
    Ok(None)
}

/// Whether the faces of the cut `f` are told to keep behind each of its mouths, all of them flat, or to
/// stand out of one by less than the zone, which counts as level with it. Then nothing stands out of the
/// cut: what does crosses a mouth, and is in front of it there.
///
/// # Errors
///
/// A spent budget and a stop.
fn keeps_behind(body: &Brep, f: &Feature, walk: &mut Walk<'_>) -> Result<bool, InsertError> {
    let mut own = BTreeSet::new();
    for &w in &f.faces {
        walk.step()?;
        own.insert(w);
    }
    let mut mouths = BTreeSet::from([f.support]);
    let mut boxes = Vec::new();
    for face in own.iter().filter_map(|&w| body.face(w)) {
        for u in face.uses() {
            for fin in u.edge().fins() {
                walk.step()?;
                if !own.contains(&fin.face) {
                    mouths.insert(fin.face);
                }
            }
        }
        let Some(held) = paid_box(face, false, walk)? else {
            return Ok(false);
        };
        boxes.push(held);
    }
    let zone = Ivl::from(body.resolution().zone().mm());
    for m in mouths {
        walk.step()?;
        let flat = matches!(
            body.face(m).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        );
        let Some(mouth) = flat
            .then(|| scx_bodyq::outward_plane(body, m).ok())
            .flatten()
        else {
            return Ok(false);
        };
        for held in &boxes {
            walk.step()?;
            let behind = |c: Point3| (over_plane(c, mouth.point, mouth.outward) - zone).hi < 0.0;
            if !held.corners().into_iter().all(behind) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `body` with `asks` blended and the features of `kept` kept (module docs), all its steps on one budget: a
/// step that runs out of it, or is stopped, is named as that and not as a feature that is not kept.
///
/// # Errors
///
/// [`InsertError::Kept`] where a step does not finish, and [`blend_step`]'s errors of the body
/// without the features; a spent budget and a stop.
pub(crate) fn blend_kept(
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let ran_out = cx.scratch.overruns();
    let since = cx.scratch.charged();
    // a hole that ends inside a boss is no face of it, and would be filled up to the boss's foot
    let made = match pocket::without(since, body, asks, kept, cx) {
        Ok(Some(on)) => pocket::blend(since, body, asks, (on, kept), opts, cx),
        Ok(None) => kept_in_steps(since, body, asks, kept, opts, cx),
        Err(e) => Err(e),
    };
    made.map_err(|e| match (&e, e.kind()) {
        (InsertError::Kept { .. }, ErrorKind::Cancelled) => InsertError::Stopped,
        // a limit of a step's own is no overrun
        (InsertError::Kept { .. }, ErrorKind::Exhausted) if cx.scratch.overruns() > ran_out => {
            crate::carry_on::stopped(ErrorKind::Exhausted, cx)
        }
        _ => e,
    })
}

/// [`blend_kept`] of an operation that began at `since`, its steps' errors as they are.
#[expect(
    clippy::too_many_lines,
    reason = "one sequence of body edits: delete, blend, then cut and put back"
)]
fn kept_in_steps(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let first = kept
        .features
        .first()
        .map_or(FaceId::from_raw(0), |f| f.support);
    let refuse = |face: FaceId| move |cause: KeepError| InsertError::Kept { face, cause };
    let gone: Vec<FaceId> = kept.features.iter().flat_map(|f| f.faces.clone()).collect();
    // the bosses that are put back as they stand come off by themselves, the rest is deleted from what is left
    let standing: Vec<(FaceId, &Alone)> = (kept.features.iter())
        .filter_map(|f| Some((f.support, f.column.as_ref()?.alone.as_ref()?)))
        .collect();
    let taken = if standing.is_empty() {
        None
    } else {
        Some(reading(since, cx, |budget, cx| {
            alone::without(body, &standing, &mut Walk::new(budget, cx.stop), cx)
        })?)
    };
    let off: BTreeSet<FaceId> = (standing.iter())
        .flat_map(|(_, boss)| boss.faces.iter().copied())
        .collect();
    let rest: Vec<FaceId> = gone.iter().copied().filter(|f| !off.contains(f)).collect();
    let deleted = match taken {
        Some((bare, changes)) if rest.is_empty() => Bare {
            body: bare,
            changes,
        },
        taken => {
            let from = taken.as_ref().map_or(body, |(b, _)| b);
            let done = step(since, cx, |cx| {
                scx_local::delete_picks_alone(from, &rest, cx)
            })
            .map_err(|e| refuse(first)(KeepError::Delete(e)))?;
            Bare {
                changes: match taken {
                    Some((_, first)) => reading(since, cx, |budget, cx| {
                        let walk = &mut Walk::new(budget, cx.stop);
                        then_paid(first, done.changes, &done.body, walk)
                    })?,
                    None => done.changes,
                },
                body: done.body,
            }
        }
    };
    let Blended {
        done,
        mut made,
        corners: mut shaped,
        ends: _,
    } = noted(
        since,
        cx,
        |cx| step_within(&deleted.body, asks, opts, cx),
        |b| b.done.report.work,
    )?;
    // what that blend says of the picks holds for the whole one (a far edge rolled past, row PF9623)
    let of_pick = |w: &Warning| {
        matches!(w.kind, WarningKind::PickNotHonoured { .. })
            && asks
                .iter()
                .flat_map(|a| &a.edges)
                .any(|&e| w.entity == Entity::Edge(e))
    };
    for w in done.report.warnings.iter().filter(|w| of_pick(w)) {
        cx.scratch.note_warning(*w);
    }
    let mut changes = reading(since, cx, |budget, cx| {
        let walk = &mut Walk::new(budget, cx.stop);
        then_paid(deleted.changes, done.changes, &done.body, walk)
    })?;
    let mut at = done.body;
    let live = |r0: &Brep, e: Entity| -> Origin {
        let here = match e {
            Entity::Face(f) => r0.face(f).is_some().then_some(Origin::Face(f)),
            Entity::Edge(g) => r0.edge(g).is_some().then_some(Origin::Edge(g)),
            Entity::Vertex(v) => r0.vertex(v).is_some().then_some(Origin::Vertex(v)),
            _ => None,
        };
        here.unwrap_or(Origin::Free)
    };
    // the cuts: what is left of the round in the body
    let blind = |f: &&Feature| f.column.is_none() && f.through.is_none() && f.beside.is_none();
    if kept.features.iter().any(|f| blind(&f)) {
        let face = kept
            .features
            .iter()
            .find(blind)
            .map_or(first, |f| f.support);
        let cuts: Vec<FaceId> = kept
            .features
            .iter()
            .filter(blind)
            .flat_map(|f| f.faces.clone())
            .collect();
        // perf: SD91: three Booleans' worth of work for a cut (its void, the void's mouth moved,
        // the round less it). Instructions of the whole op under Sample, R0 ∩ B before row
        // PF7372 -> now (the pin): a hole down a wall in a rim round's band 0.279G -> 0.729G
        // (0.749G), one down the top 0.200G -> 0.199G (the pin refuses it), one in a straight
        // round's band 0.104G -> 0.100G (0.181G); under a law round 7 -> 9 10.81G -> 6.33G
        // (0.568G), astride a law round 0.2 -> 12.2's contact line 17.88G -> 8.36G (0.608G). The
        // hole down the wall is dearer because the void has two traced sections of its own: its
        // mouth on the shaft, and that mouth moved out
        let Void {
            body: void,
            changes: of_void,
            work: _,
        } = noted(
            since,
            cx,
            |cx| {
                opened_void(
                    &deleted.body,
                    body,
                    &Round {
                        body: &at,
                        asks,
                        made: &made,
                        corners: &shaped,
                    },
                    &cuts,
                    face,
                    cx,
                )
            },
            |v| v.work,
        )?;
        let step = op(since, &at, &void, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(face)(KeepError::Boolean(e)))?;
        // the void's entities stand for the body's they came from, where the round left them
        let named = |e: Entity, pay: &mut dyn FnMut(usize) -> Result<(), InsertError>| {
            let created = match e {
                Entity::Face(x) => of_void.faces.origins(x),
                Entity::Edge(x) => of_void.edges.origins(x),
                Entity::Vertex(x) => of_void.vertices.origins(x),
                _ => None,
            };
            let Some(os) = created else {
                pay(1)?;
                return Ok(vec![Origin::Free]);
            };
            pay(os.as_slice().len())?;
            let of_body = os.iter().map(|o| match *o {
                Origin::Operand(op, x) if op.raw() == 1 => live(&at, x),
                _ => Origin::Free,
            });
            Ok(of_body.collect())
        };
        changes = reading(since, cx, |budget, cx| {
            carried_over(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                named,
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        at = step.body;
    }
    // the bosses: each with the column under its footprint
    let reaching = |edge: scx_brep::EdgeId, support: FaceId| {
        body.edge(edge)
            .is_some_and(|e| e.fins().any(|f| f.face == support))
            || (kept.ending.get(&support)).is_some_and(|on| on.contains(&edge))
    };
    // the bosses alone, by the body's own ids: the body less the body without its features
    let mut stood: Option<Brep> = None;
    let mut unbossed: Option<Brep> = None;
    // the round before any boss is put back, once one is, with its made faces and corners
    let mut rounded: Option<(Brep, Vec<MadeFace>, Vec<crate::MadeCorner>)> = None;
    for (support, alone) in &standing {
        // the fill runs round the boss, whatever edge it is of: it only adds. A round that takes away beside it
        // may take what the boss stands on
        let other = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let mut boxes = Vec::with_capacity(alone.faces.len());
            for &f in &alone.faces {
                walk.step()?;
                boxes.push(body.face(f).and_then(scx_brep::Face::bounding_box));
            }
            let mut rounds = Vec::new();
            for m in &made {
                walk.step()?;
                if !kept.adding.contains(&m.edge) {
                    let of = at.face(m.face).and_then(scx_brep::Face::bounding_box);
                    rounds.push((m.face, of));
                }
            }
            Ok(not_clear(&boxes, &rounds).map(|face| (face, rounds)))
        })?;
        let other = match other {
            // perf: scx issue 3805: a certified box of each face of the boss and of each round that takes
            // away, only where their first boxes, which may be wide, are not clear of each other
            Some((face, rounds)) => {
                let tight = |b: &Brep, f: FaceId, cx: &mut Cx<'_>| match scx_bodyq::tight_box(
                    b,
                    Entity::Face(f),
                    cx,
                ) {
                    Ok(b) => Ok(Some(b)),
                    Err(e) if crate::carry_on::stops(e.kind()) => {
                        Err(crate::carry_on::stopped(e.kind(), cx))
                    }
                    Err(_) => Ok(None),
                };
                let mut boxes = Vec::with_capacity(alone.faces.len());
                for &f in &alone.faces {
                    boxes.push(tight(body, f, cx)?);
                }
                let mut near = Vec::with_capacity(rounds.len());
                for (f, _) in rounds {
                    near.push((f, tight(&at, f, cx)?));
                }
                within_budget(since, cx)?;
                not_clear(&boxes, &near).map(|_| face)
            }
            None => None,
        };
        if let Some(face) = other {
            return Err(refuse(*support)(KeepError::OtherRound { face }));
        }
        let solid = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            alone::solid(body, *support, (alone, alone::Of::Matter), &mut walk, cx)
        })?;
        let Some((boss, own)) = solid else {
            return Err(refuse(*support)(KeepError::SidesNotTold {
                support: *support,
                sides: alone.faces.iter().copied().collect(),
            }));
        };
        let step = op(since, &at, &boss, BooleanOp::Union, cx)
            .map_err(|e| refuse(*support)(KeepError::Boolean(e)))?;
        let tool = Kit {
            body: boss,
            changes: own,
        };
        let first = match rounded {
            None => Some(copied((&made, &shaped), since, cx)?),
            Some(_) => None,
        };
        changes = reading(since, cx, |budget, cx| {
            joined(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                (&tool, body),
                |e| live(&at, e),
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        let before = core::mem::replace(&mut at, step.body);
        if let Some((made, shaped)) = first {
            rounded = Some((before, made, shaped));
        }
    }
    for f in &kept.features {
        let Some(Column {
            frame,
            segs,
            footbox: _,
            walls,
            over,
            slopes,
            alone,
            adds: _,
        }) = &f.column
        else {
            continue;
        };
        if alone.is_some() {
            continue;
        }
        let up: Vec3 = frame.z().into();
        let o = frame.origin();
        let depth_of = |b: Extent3d| {
            b.corners()
                .into_iter()
                .map(|c| (o - c).dot(up))
                .fold(0.0, f64::max)
        };
        let mut sheet = scx_num::extent3d::Hull3d::EMPTY;
        for m in made.iter().filter(|m| reaching(m.edge, f.support)) {
            if let Some(b) = at.face(m.face).and_then(scx_brep::Face::bounding_box) {
                sheet.add_extent(b);
            }
        }
        let Some(sheet) = sheet.finish() else {
            continue;
        };
        let depth = depth_of(sheet) + sheet.max_length();
        let whole = body.bounding_box().unwrap_or(sheet);
        let height = whole
            .corners()
            .into_iter()
            .map(|c| (c - o).dot(up))
            .fold(0.0, f64::max)
            + whole.max_length();
        // a boss with leaning sides: itself, its foot moved down past the blend
        let sloped = match slopes {
            None => None,
            Some(s) => {
                let alone = if let Some(alone) = stood.take() {
                    alone
                } else {
                    let alone = op(since, body, &deleted.body, BooleanOp::Subtract, cx)
                        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
                    alone.body
                };
                let boss = noted(
                    since,
                    cx,
                    |cx| carried_boss(&alone, s, frame, depth_of(sheet), f.support, cx),
                    |_| 0,
                )?;
                stood = Some(alone);
                Some(boss)
            }
        };
        let mut plugs = None;
        let (mut column, cap) = if let Some(c) = sloped {
            plugs = c.plugs;
            (c.body, Some(c.cap))
        } else {
            let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
                .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
            let top = if over.is_some() { 0.0 } else { height };
            let span = Span::new(Length::from_mm(-depth), Length::from_mm(top));
            let made = noted(since, cx, |cx| extrude(&region, frame, span, cx), |_| 0)
                .map_err(|e| refuse(f.support)(KeepError::Make(e)))?;
            (made.body, None)
        };
        if let (Some([x0, y0, x1, y1]), None) = (*over, cap) {
            // the prism over the support holding the boss, on the footprint's column below
            let [a, b, c, d] =
                [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[u, v]| Point2::new(u, v));
            let sides = vec![
                Segment::line(a, b),
                Segment::line(b, c),
                Segment::line(c, d),
                Segment::line(d, a),
            ];
            let rect = Region::new(sides, Vec::new(), cx.doc.resolution())
                .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
            let prism = noted(since, cx, |cx| extrude(&rect, frame, span, cx), |_| 0)
                .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
                .body;
            let joined = op(since, &column, &prism, BooleanOp::Union, cx)
                .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
            column = joined.body;
        }
        // perf: SD92: a boss with a polynomial NURBS footprint makes NURBS walls on both the
        // boss and its column; these two Booleans then cost 47.7G instructions for the 4-span
        // spline boss under a round r 8 (main refused it at 0.325G; pin figure owed)
        let tool = if let Some(s) = slopes {
            // a part with its bosses gone, so no wall of the carried boss is a wall of it
            let part = match &unbossed {
                Some(part) => part,
                None => unbossed.insert(noted(
                    since,
                    cx,
                    |cx| without_bosses(body, &deleted.body, kept, cx),
                    |_| 0,
                )?),
            };
            let (under, [grown, met], _) = noted(
                since,
                cx,
                |cx| {
                    boss_and_under(
                        part,
                        (&column, column.bounding_box().unwrap_or(whole)),
                        frame,
                        cx,
                    )
                },
                |r| r.2,
            )
            .map_err(refuse(f.support))?;
            let changes = reading(since, cx, |budget, cx| {
                let walk = &mut Walk::new(budget, cx.stop);
                then_paid(tool_is_new(grown, walk)?, met, &under, walk)
            })?;
            let tool = Kit {
                body: under,
                changes,
            };
            let (told, _) = noted(
                since,
                cx,
                |cx| piece_at_foot(body, &tool.body, &s.rim, f.support, cx),
                |r| r.1,
            )?;
            match (told, &plugs) {
                // a bore that ends on the support is open down to it
                (Some(held), Some(plugs)) => {
                    let open = op(since, &held, plugs, BooleanOp::Subtract, cx)
                        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
                    let changes = reading(since, cx, |budget, cx| {
                        let walk = &mut Walk::new(budget, cx.stop);
                        let bored = tool_is_new(open.changes, walk)?;
                        then_paid(tool.changes, bored, &open.body, walk)
                    })?;
                    Some(Kit {
                        changes,
                        body: open.body,
                    })
                }
                (told, _) => told.map(|body| Kit { body, ..tool }),
            }
        } else {
            let done = op(since, body, &column, BooleanOp::Intersect, cx)
                .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
            let mut tool = Kit {
                body: done.body,
                changes: done.changes,
            };
            // past a gap in the part the column holds nothing of what the boss stands on
            if solids_in(since, &tool.body, cx)? > 1 {
                with_boss(&tool.body, walls, &tool.changes, since, cx)?.map(|body| {
                    tool.body = body;
                    tool
                })
            } else {
                Some(tool)
            }
        };
        let not_told = || {
            refuse(f.support)(KeepError::SidesNotTold {
                support: f.support,
                sides: walls.clone(),
            })
        };
        let mut tool = tool.ok_or_else(not_told)?;
        // the sides end where they first meet the round: where they come out of it again further
        // down, that piece is not joined to the boss, and goes (row PF9565). Told by the solids the
        // round leaves of the tool, not by the faces that show once it is united: two that only
        // touch along a line or in a point may show as one face.
        // The cells keep every wall, so a place thinner than the resolution is not refused here, as it
        // would be of a Boolean asked for it.
        // perf: SD442: the cells of the round and the tool for each boss, about one Boolean; where
        // there are several, one Boolean more to part the tool. The whole blend, before and after, in
        // instructions under Sample (Prove): the user's cone r 8 153M to 220M (222M to 362M), and where
        // there are two, r 15.4, 381M to 1778M (965M to 4257M); an upright post r 8 131M to 190M
        let (round, rounds, turned) = match &rounded {
            Some((b, m, c)) => (b, m, c),
            None => (&at, &made, &shaped),
        };
        let near = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let rolls = |e| reaching(e, f.support);
            Near::of(body, asks, (rounds, turned), rolls, &mut walk)
        })?;
        let cells = noted(
            since,
            cx,
            |cx| merge(&[&tool.body, round], cx)?.cells(cx),
            |c| c.done.report.work,
        )
        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let left = |r: scx_brep::RegionId| cells.regions.get(&r) == Some(&Membership::A);
        let (places, met) = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let (of, c) = (&cells.done.body, &cells.done.changes);
            let met = near.met(of, c, left, (o, up), &mut walk)?;
            walk.steps(cells.regions.len())?;
            Ok((cells.regions.keys().filter(|r| left(**r)).count(), met))
        })?;
        // what such a round takes under the boss is not the boss's: a piece of its own, it goes with
        // those above, as the rim of a short bar's other end (issue #4102). Only where the boss's
        // own piece holds some of it is the round in the way: it would be filled there (`near`).
        // perf: #4102: where the column comes to such a round, refused before: a Boolean to part the
        // tool, and one more where there are several pieces. Where it comes to a face of the part
        // below the support, and another round is asked: a Boolean to part it, the support's own
        // rounds once more, and a Boolean with those
        if places > 1 || met != Met::default() {
            let past = op(since, &tool.body, round, BooleanOp::Subtract, cx)
                .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
            let apart = reading(since, cx, |budget, cx| {
                let mut walk = Walk::new(budget, cx.stop);
                for _ in body
                    .face(f.support)
                    .into_iter()
                    .flat_map(scx_brep::Face::uses)
                {
                    walk.steps(1 + walls.len())?;
                }
                let foot = rim_of(body, f.support, walls);
                let mut held = at_rim(body, &foot, &past.body, f.support, budget, cx)?;
                // read for what stands above the support, and again where pieces are taken out
                let mut walk = Walk::new(budget, cx.stop);
                for _ in past.body.faces().flat_map(scx_brep::Face::uses) {
                    walk.steps(2)?;
                }
                held.joined.extend(above(&past.body, o, up));
                held.apart(&past.body, &mut walk)
            })?
            .ok_or_else(not_told)?;
            let met = reading(since, cx, |budget, cx| {
                let mut walk = Walk::new(budget, cx.stop);
                walk.steps(apart.len())?;
                let gone: BTreeSet<_> = apart.iter().copied().collect();
                let kept = |r| !gone.contains(&r);
                near.met(&past.body, &past.changes, kept, (o, up), &mut walk)
            })?;
            if let Some(face) = met.other {
                return Err(refuse(f.support)(KeepError::OtherRound { face }));
            }
            let piece = if apart.is_empty() {
                None
            } else {
                Some(less_solids(since, &past.body, &apart, cx)?.ok_or_else(not_told)?)
            };
            if met.part {
                let ((own, places), among) = reading(since, cx, |budget, cx| {
                    let mut walk = Walk::new(budget, cx.stop);
                    let own = near.own_asks(asks, &mut walk)?;
                    Ok((own, near.among(f.support, &mut walk)?))
                })?;
                let alone = match noted(
                    since,
                    cx,
                    |cx| step_within(&deleted.body, &own, opts, cx),
                    |b| b.done.report.work,
                ) {
                    Ok(alone) => alone,
                    // an end whose place was not told is no word on the boss: it stays the pick's own
                    Err(why) if why.end_unread() => {
                        let picks = own.first().map_or(&[][..], |a| &a.edges);
                        return Err(why.end_on_part_of(picks));
                    }
                    Err(why) => {
                        let why = crate::insert::asks_as_given(why, &places);
                        return Err(among.not_told(why));
                    }
                };
                let held = piece.as_ref().unwrap_or(&past.body);
                let shared = match op(since, held, &alone.done.body, BooleanOp::Intersect, cx) {
                    Ok(shared) => shared,
                    Err(e) => return Err(among.not_told(refuse(f.support)(KeepError::Boolean(e)))),
                };
                let filled = reading(since, cx, |budget, cx| {
                    let mut walk = Walk::new(budget, cx.stop);
                    for r in shared.body.regions() {
                        walk.step()?;
                        if r.is_solid() {
                            return Ok(true);
                        }
                    }
                    Ok(false)
                })?;
                if filled {
                    return Err(among.taken());
                }
            }
            if let Some(piece) = piece {
                let changes = reading(since, cx, |budget, cx| {
                    let walk = &mut Walk::new(budget, cx.stop);
                    let parted = tool_is_new(past.changes, walk)?;
                    then_paid(tool.changes, parted, &piece, walk)
                })?;
                tool = Kit {
                    changes,
                    body: piece,
                };
            }
        }
        let step = op(since, &at, &tool.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        if let (Some(cap), Some(s)) = (cap, slopes) {
            // the sides close where nothing is left of the face moved down
            let left = from_tool(&step.changes, &from_tool(&tool.changes, &[cap]));
            if left.iter().any(|&g| step.body.face(g).is_some()) {
                return Err(refuse(f.support)(s.open(f.support, None)));
            }
        }
        let first = match rounded {
            None => Some(copied((&made, &shaped), since, cx)?),
            Some(_) => None,
        };
        changes = reading(since, cx, |budget, cx| {
            joined(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                (&tool, body),
                |e| live(&at, e),
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        let before = core::mem::replace(&mut at, step.body);
        if let Some((made, shaped)) = first {
            rounded = Some((before, made, shaped));
        }
    }
    // the cuts with a boss across their mouth: each open beside its boss, then the boss
    // perf: scx issue 2834: up to seven Booleans and two moves for each such pair, where the round went
    // round the boss by itself before (a round short of the mouth, with proofs): 4.0G to 5.5G instructions
    // with the checks after it, debug build. Sampled, and past the mouth, nothing right came out before
    // the floor of a bore in such a boss is no top of it
    let cuts: BTreeSet<FaceId> = (kept.features.iter())
        .filter(|f| f.through.is_some())
        .flat_map(|f| f.faces.iter().copied())
        .collect();
    for f in kept.features.iter().filter(|f| f.beside.is_some()) {
        let refuse = refuse(f.support);
        // the cut and the boss are off the body by now: neither may be left out
        let not_told = || {
            refuse(KeepError::SidesNotTold {
                support: f.support,
                sides: f.faces.clone(),
            })
        };
        let flat = crate::runout::outward(body, f.support).zip(
            body.face(f.support)
                .and_then(|s| s.uses().map(|u| u.start().point()).next()),
        );
        let (up, o) = flat.ok_or_else(not_told)?;
        let fill = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let mut fills = Vec::new();
            for m in &made {
                walk.steps(1 + body.edge(m.edge).map_or(0, |e| e.fins().count()))?;
                if reaching(m.edge, f.support) {
                    fills.push(m.face);
                }
            }
            height_of(&at, &fills, (o, up), &mut walk)
        })?
        .ok_or_else(not_told)?;
        let (void, ends) = noted(
            since,
            cx,
            |cx| open_beside(body, [&deleted.body, &at], fill, (f, &cuts), cx),
            |v| v.0.work,
        )?;
        let step = op(since, &at, &void.body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        // an end that shows is in the fill, and so is a boss's top: how the cut goes on there is not told
        let stops = from_tool(&step.changes, &ends);
        if stops.iter().any(|&g| step.body.face(g).is_some()) {
            return Err(refuse(match f.beside {
                Some(Mouth::Under(edge)) => KeepError::SealedCut {
                    edge,
                    cut: f.faces.clone(),
                },
                _ => KeepError::SidesNotTold {
                    support: f.support,
                    sides: f.faces.clone(),
                },
            }));
        }
        changes = reading(since, cx, |budget, cx| {
            carried_over(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                // the walls continued through the fill are new faces
                |_, _| Ok(vec![Origin::Free]),
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        at = step.body;
        let bosses = op(since, body, &deleted.body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        // one across the mouth, or more
        let (held, others) = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let held = solids_of(&bosses.body, &f.faces, &bosses.changes, &mut walk)?;
            let others = apart_from(&bosses.body, &held, &mut walk)?;
            Ok((held, others))
        })?;
        let told = if held.is_empty() {
            None
        } else {
            less_solids(since, &bosses.body, &others, cx)?
        };
        let boss = Kit {
            body: told.ok_or_else(not_told)?,
            changes: bosses.changes,
        };
        let step = op(since, &at, &boss.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        changes = reading(since, cx, |budget, cx| {
            joined(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                (&boss, body),
                |e| live(&at, e),
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        at = step.body;
    }
    // what the deletion filled is taken away before the prisms, whose sides then graze no wall that
    // leaves them by a hair
    if let Some((less, mapped, _)) = noted(
        since,
        cx,
        |cx| less_filled(body, &deleted.body, &at, kept, Plug::Before, cx),
        |r| r.as_ref().map_or(0, |r| r.2),
    )? {
        changes = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            carry_made_by(&mut made, &mut shaped, &mapped, &less, &mut |n| {
                walk.steps(n)
            })?;
            then_paid(changes, mapped, &less, &mut walk)
        })?;
        at = less;
    }
    // the cuts under a fill: the round less its fill in each cut's prism, `R0 \ (C \ B)`. Where a prism first comes
    // out of the fill is read with all of them closed: of two that cross in the fill the one opened first would part
    // the other's run, and what lies past the crossing would stay (scx issue 4036). A cut whose mouth lies in the
    // prism of another ends in that one, so those come last and are read with the others open
    let ends = |f: &Feature| f.through.as_ref().is_some_and(|t| t.ends_in_other);
    let features = || kept.features.iter().enumerate();
    let in_turn = (features().filter(|(_, f)| !ends(f))).chain(features().filter(|(_, f)| ends(f)));
    let mut closed: Option<(bool, Brep)> = None;
    for (i, f) in in_turn {
        let Some(Through {
            frame,
            segs,
            opened: None,
            ..
        }) = &f.through
        else {
            continue;
        };
        let o = frame.origin();
        let up: Vec3 = frame.z().into();
        // the prism's furthest run, past the round and the body each way
        let Some(whole) = at
            .bounding_box()
            .into_iter()
            .chain(body.bounding_box())
            .reduce(Extent3d::union)
        else {
            continue;
        };
        let reach = whole
            .corners()
            .into_iter()
            .map(|c| (c - o).dot(up).abs())
            .fold(0.0, f64::max)
            + whole.max_length();
        // on the fill's side the prism ends past the fills of the rounds that roll on the
        // support, not past the body: the pin sections only their sheets by the cut's walls,
        // and a round on another face across the air the cut opens into keeps its fill
        // (row PF5094: a hole through a window's floor under the floor corner's round, the
        // ceiling corner above it rounded too). Heights are read in the support's frame
        // ([`fill_heights`]), so the prism's end does not hang on how the part is turned. On
        // the body's side it ends past the cut's exit, short of any other round's fill there
        // (row PF5607: a bore through a shelf between two windows, both floor corners rounded).
        // the cut's healed exit: the faces its walls' neighbours other than the support (and
        // any face made from a wall) went to in the blend; deleting the walls healed them
        // over the cut, the plug's far side (row PF5607)
        let exits_of = |f: &Feature| {
            let mut exits: Vec<FaceId> = Vec::new();
            for &w in &f.faces {
                let Some(wall) = body.face(w) else { continue };
                let near = wall
                    .loops()
                    .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                    .filter_map(|e| body.edge(e))
                    .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
                    .filter(|&n| n != f.support && !gone.contains(&n))
                    .chain([w]);
                for n in near {
                    for g in changes.faces.kept(n) {
                        if at.face(g).is_some() && !exits.contains(&g) {
                            exits.push(g);
                        }
                    }
                }
            }
            exits
        };
        // the cuts this prism opens: it runs on past their ends too, through what their
        // deletion filled (row PF8843)
        let opens: Vec<(&Feature, Vec<FaceId>)> = kept
            .features
            .iter()
            .filter(|g| g.through.as_ref().is_some_and(|t| t.opened == Some(i)))
            .map(|g| (g, exits_of(g)))
            .collect();
        let exits = exits_of(f);
        // whether the boss a bore is in comes back as it was, the bore open in it
        let put_back = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            for k in &kept.features {
                walk.step()?;
                if k.column.is_some() || k.beside.is_some() {
                    walk.steps(k.faces.len())?;
                    if k.faces.contains(&f.support) {
                        return Ok(true);
                    }
                }
            }
            Ok(false)
        })?;
        let Some(Heights { fill, inward, sign }) = noted(
            since,
            cx,
            |cx| {
                fill_heights(
                    body,
                    &at,
                    (&made, &kept.ending),
                    f,
                    &exits,
                    &opens,
                    (reach, put_back),
                    cx,
                )
            },
            |_| 0,
        )
        .map_err(refuse(f.support))?
        else {
            continue;
        };
        let span = if sign > 0.0 {
            Span::new(Length::from_mm(-inward), Length::from_mm(fill))
        } else {
            Span::new(Length::from_mm(-fill), Length::from_mm(inward))
        };
        let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
            .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
        let column = noted(since, cx, |cx| extrude(&region, frame, span, cx), |_| 0)
            .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
            .body;
        // perf: SD302: the walls' delete, the blend without them and these two Booleans take
        // the edge-contact round r 3 over a hole through its floor from 40.82M (main, the hole
        // bridged) to 172.13M instructions (4.2x; pin figure not measured); trimming the round
        // at the cut's walls directly would save the Booleans
        let tool = op(since, &column, body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        // the walls end where they first come out of the fill, as a boss's end where they first meet
        // the round: a wall that leans over the cut may have fill further up that no cut reaches from
        // its mouth, and that stays (row PF9565)
        // perf: SD442: one Boolean more for each cut, to part what the prism takes. Not by the cells, as
        // a boss's: the prism's sides may graze the cut's own walls, and cells that keep both walls there
        // have no order about their edge. The whole blend, before and after, under Sample (Prove): a hole
        // under a leaning wall r 6 206M to 334M (357M to 551M), r 9 352M to 1246M (797M to 2400M); a bore
        // at 30 degrees out through the wall r 3.5 367M to 748M (548M to 1159M)
        let taken = op(
            since,
            &tool.body,
            (closed.as_ref().filter(|(last, _)| *last == ends(f))).map_or(&at, |(_, b)| b),
            BooleanOp::Intersect,
            cx,
        )
        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let mut near = None;
        // the solids of it on a mouth, where there is more than one and the mouths are told
        let mut at_mouth = None;
        if solids_in(since, &taken.body, cx)? > 1 {
            let not_told = || {
                refuse(f.support)(KeepError::SidesNotTold {
                    support: f.support,
                    sides: f.faces.clone(),
                })
            };
            // what holds a part of a cut the deletion filled, by a face of that cut or by a mouth. Any
            // mouth: a cut may cross the corner, out of the fill and on through the wall
            let mut rim = BTreeSet::new();
            for g in [f].into_iter().chain(opens.iter().map(|(g, _)| *g)) {
                let beside: BTreeSet<FaceId> = g
                    .faces
                    .iter()
                    .filter_map(|&w| body.face(w))
                    .flat_map(|w| w.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
                    .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
                    .filter(|n| !g.faces.contains(n))
                    .collect();
                for face in beside {
                    rim.extend(rim_of(body, face, &g.faces));
                }
            }
            let mut held = reading(since, cx, |budget, cx| {
                at_rim(body, &rim, &taken.body, f.support, budget, cx)
            })?;
            at_mouth = (!held.unread).then(|| &held.joined | &held.unsure);
            held.joined.extend(
                from_tool(&tool.changes, &gone)
                    .into_iter()
                    .flat_map(|w| taken.changes.faces.kept(w))
                    .filter_map(|w| taken.body.face(w))
                    .flat_map(solids),
            );
            let apart = reading(since, cx, |budget, cx| {
                held.apart(&taken.body, &mut Walk::new(budget, cx.stop))
            })?;
            let apart = apart.ok_or_else(not_told)?;
            if !apart.is_empty() {
                let piece = less_solids(since, &taken.body, &apart, cx)?.ok_or_else(not_told)?;
                near = Some(piece);
            }
        }
        if f.through.as_ref().is_some_and(|t| t.goes == Goes::Slanting) {
            // what is taken over a mouth ends at a face of the part, or with the prism: the cut meets the part
            // before it is out of the fill. Not where the prism, run on behind the mouth, crosses another cut. The
            // face that a cut opened with this one lies in counts too: no part of it is left in the prism
            // where the two are one bore
            let own: BTreeSet<FaceId> = (opens.iter())
                .flat_map(|(g, _)| &g.faces)
                .chain(&f.faces)
                .copied()
                .chain([f.support])
                .collect();
            let end = if sign > 0.0 { fill } else { -fill };
            let zone = body.resolution().zone().mm();
            let meets = reading(since, cx, |budget, cx| {
                let mut walk = Walk::new(budget, cx.stop);
                walk.steps(own.len() + column.faces().len())?;
                let of_tool = (tool.changes.faces).kept_index(|n| walk.steps(n))?;
                let of_taken = (taken.changes.faces).kept_index(|n| walk.steps(n))?;
                let caps = column.faces().filter(|g| match g.surface() {
                    Surface::Plane(p) => {
                        Vec3::from(p.frame().z()).cross(up).length() <= SQUARE
                            && ((p.frame().origin() - o).dot(up) - end).abs() <= zone
                    }
                    _ => false,
                });
                let mut ends: Vec<FaceId> = caps.flat_map(|g| of_tool.of(g.id())).collect();
                for (g, from) in &tool.changes.faces.created {
                    walk.steps(1 + from.as_slice().len())?;
                    let of_part = from.iter().any(|o| {
                        matches!(*o, Origin::Operand(op, Entity::Face(g)) if op.raw() == 1 && !own.contains(&g))
                    });
                    ends.extend(of_part.then_some(*g));
                }
                for g in ends {
                    for g in of_taken.of(g) {
                        walk.step()?;
                        let over_mouth = |g: scx_brep::Face<'_>| {
                            (at_mouth.as_ref()).is_none_or(|at| solids(g).any(|r| at.contains(&r)))
                        };
                        if taken.body.face(g).is_some_and(over_mouth) {
                            return Ok(true);
                        }
                    }
                }
                Ok(false)
            })?;
            if meets {
                let edge = made.iter().find(|m| reaching(m.edge, f.support));
                return Err(refuse(f.support)(match edge {
                    Some(m) => KeepError::SealedCut {
                        edge: m.edge,
                        cut: f.faces.clone(),
                    },
                    None => KeepError::SidesNotTold {
                        support: f.support,
                        sides: f.faces.clone(),
                    },
                }));
            }
        }
        let step = op(
            since,
            &at,
            near.as_ref().unwrap_or(&tool.body),
            BooleanOp::Subtract,
            cx,
        )
        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        // the cut's walls continued through the fill are new faces
        changes = reading(since, cx, |budget, cx| {
            carried_over(
                (changes, &mut made, &mut shaped),
                (step.changes, &step.body),
                |_, pay| {
                    pay(1)?;
                    Ok(vec![Origin::Free])
                },
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        let before = std::mem::replace(&mut at, step.body);
        if closed.as_ref().is_none_or(|(last, _)| *last != ends(f)) {
            closed = Some((ends(f), before));
        }
    }
    // and where one cut opens another, after them: that mouth may cross the line the round ends on
    // and would meet the fill there in a tangent curve (as in row PF7372), were the fill over it not gone
    if let Some((less, mapped, _)) = noted(
        since,
        cx,
        |cx| less_filled(body, &deleted.body, &at, kept, Plug::After, cx),
        |r| r.as_ref().map_or(0, |r| r.2),
    )? {
        changes = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            carry_made_by(&mut made, &mut shaped, &mapped, &less, &mut |n| {
                walk.steps(n)
            })?;
            then_paid(changes, mapped, &less, &mut walk)
        })?;
        at = less;
    }
    // what stands in a cut and out of its mouth went with the cut's faces, and is no part of the body the
    // round was made on. All of the body outside that one is joined: a round that only adds leaves every part
    // of it, and what is there again already, a boss, stays as it is
    if let Some((out, support)) = standing_out(since, body, &deleted.body, kept, cx)? {
        // a round that takes away would cut a peg off its lower part, or leave a notch in it. This is no guard
        // for every contact line that crosses the cut: only what stands out of the mouth is looked at, and
        // the notch below it is row PF12511
        let mut taking = Vec::new();
        reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            for m in &made {
                walk.step()?;
                if !kept.adding.contains(&m.edge) {
                    taking.push(m.face);
                }
            }
            Ok(())
        })?;
        let reached = |of: &Brep, cx: &mut Cx<'_>| {
            reading(since, cx, |budget, cx| {
                reached_by(&at, &taking, of, &mut Walk::new(budget, cx.stop))
            })
        };
        let mut missed = true;
        if reached(&out.body, cx)?.is_some() {
            // a boss there may be put back already: what counts is what is missing still
            let missing = op(since, &out.body, &at, BooleanOp::Subtract, cx)
                .map_err(|e| refuse(support)(KeepError::Boolean(e)))?
                .body;
            missed = solids_in(since, &missing, cx)? > 0;
            if missed && let Some(face) = reached(&missing, cx)? {
                return Err(refuse(support)(KeepError::StandsInCut { support, face }));
            }
        }
        if missed {
            let step = op(since, &at, &out.body, BooleanOp::Union, cx)
                .map_err(|e| refuse(support)(KeepError::Boolean(e)))?;
            changes = reading(since, cx, |budget, cx| {
                joined(
                    (changes, &mut made, &mut shaped),
                    (step.changes, &step.body),
                    (&out, body),
                    |e| live(&at, e),
                    &mut Walk::new(budget, cx.stop),
                )
            })?;
            at = step.body;
        }
    }
    // asked to keep the far edge, the round rolled past it: the pick is named
    if opts.edge_overflow == crate::EdgeOverflow::KeepEdges {
        for &(e, _) in &kept.past {
            cx.scratch.note_warning(crate::insert::rolled_past(e));
        }
    }
    reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        let mut holes = Vec::new();
        for f in &kept.features {
            walk.steps(1 + f.mouths.len())?;
            holes.extend(f.mouths.iter().map(|&(e, hole)| (f.support, e, hole)));
        }
        let to = (&at, &changes, Back::Put);
        mouths_open(body, to, (&holes, &kept.adding), &mut walk)
    })?;
    let changes = reading(since, cx, |budget, cx| {
        named_again(changes, &at, &mut Walk::new(budget, cx.stop))
    })?;
    within_budget(since, cx)?;
    let report = reported(&at, cx.scratch.charged().saturating_sub(since));
    Ok(Blended::new(Done::new(at, changes, report), made, shaped))
}

impl Slopes {
    /// The refusal of these sides.
    fn open(&self, support: FaceId, why: Option<LocalError>) -> KeepError {
        KeepError::SidesDoNotClose {
            support,
            sides: self.walls.clone(),
            why: why.map(Box::new),
        }
    }

    /// The refusal of these sides where they are not told apart.
    fn unsure(&self, support: FaceId) -> KeepError {
        KeepError::SidesNotTold {
            support,
            sides: self.walls.clone(),
        }
    }
}

/// The Boolean `how` of `a` and `b` on what is left of the budget of the operation that began at `since`, its
/// work noted ([`noted`]).
fn op(
    since: u64,
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    step(since, cx, |cx| boolean(a, b, how, cx))
}

/// [`noted`] for a step with a report.
fn step<C, E>(
    since: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<C>, E>,
) -> Result<Done<C>, E> {
    noted(since, cx, f, |d| d.report.work)
}

/// The first of `rounds`, each a face and its box, that is not told to keep clear of a boss whose faces have
/// `boxes`: a box that is missing on either side tells nothing.
fn not_clear(boxes: &[Option<Extent3d>], rounds: &[(FaceId, Option<Extent3d>)]) -> Option<FaceId> {
    let mut hull = scx_num::extent3d::Hull3d::EMPTY;
    let mut whole = true;
    for b in boxes {
        match b {
            Some(b) => hull.add_extent(*b),
            None => whole = false,
        }
    }
    let held = hull.finish().filter(|_| whole);
    let clear = |b: &Option<Extent3d>| (held.zip(*b)).is_some_and(|(h, b)| h.are_disjoint(&b, 0.0));
    rounds.iter().find(|(_, b)| !clear(b)).map(|(f, _)| *f)
}

/// The faces and corners a blend `made`, copied for the bosses still to be put back, each paid for before.
///
/// # Errors
///
/// A spent budget and a stop.
fn copied(
    (made, corners): (&[MadeFace], &[crate::MadeCorner]),
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<(Vec<MadeFace>, Vec<crate::MadeCorner>), InsertError> {
    reading(since, cx, |budget, cx| {
        Walk::new(budget, cx.stop).steps(made.len() + corners.len())?;
        Ok((made.to_vec(), corners.to_vec()))
    })
}

/// The faces of a Boolean's result that came from its tool's `faces`.
fn from_tool(c: &Changes, faces: &[FaceId]) -> Vec<FaceId> {
    let named = |o: &Origin| matches!(*o, Origin::Operand(op, Entity::Face(f)) if op.raw() == 1 && faces.contains(&f));
    c.faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(named))
        .map(|(f, _)| *f)
        .collect()
}

/// The piece of `part` that holds what is left of the body's faces `walls`, the changes from the
/// body being `c`: `None` where none is left or they lie on several pieces, so which one the boss
/// stands on is not told, or where the piece touches another.
fn with_boss(
    part: &Brep,
    walls: &[FaceId],
    c: &Changes,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let held = reading(since, cx, |budget, cx| {
        solids_of(part, walls, c, &mut Walk::new(budget, cx.stop))
    })?;
    let mut held = held.into_iter();
    match (held.next(), held.next()) {
        (Some(one), None) => reading(since, cx, |budget, cx| {
            piece_paid(part, one, &mut Walk::new(budget, cx.stop), cx)
        }),
        _ => Ok(None),
    }
}

/// The solid regions of `part` beside what is left of the body's faces `walls`, the changes from the body
/// being `c`: what [`scx_brep::EntityChanges::kept`] gives for each, by one pass over the lists for all.
///
/// # Errors
///
/// A spent budget and a stop.
fn solids_of(
    part: &Brep,
    walls: &[FaceId],
    c: &Changes,
    walk: &mut Walk<'_>,
) -> Result<BTreeSet<scx_brep::RegionId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in faces_left(walls, c, walk)? {
        walk.step()?;
        out.extend(part.face(f).into_iter().flat_map(solids));
    }
    Ok(out)
}

/// What is left of the body's faces `walls` after the changes `c`, by one pass over the lists for all.
///
/// # Errors
///
/// A spent budget and a stop.
fn faces_left(
    walls: &[FaceId],
    c: &Changes,
    walk: &mut Walk<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    walk.steps(walls.len())?;
    let walls: BTreeSet<FaceId> = walls.iter().copied().collect();
    let from = |o: &Origin| matches!(o, Origin::Face(f) if walls.contains(f));
    let (mut left, mut gone) = (BTreeSet::new(), BTreeSet::new());
    for f in &c.faces.removed {
        walk.step()?;
        gone.insert(*f);
    }
    for m in &c.faces.merged {
        walk.steps(1 + m.absorbed.len() + m.taken.len())?;
        gone.extend(m.absorbed.iter().copied());
        if m.absorbed.iter().any(|f| walls.contains(f)) || m.taken.iter().any(from) {
            left.insert(m.survivor);
        }
    }
    for s in &c.faces.split {
        walk.steps(1 + s.pieces.len())?;
        if walls.contains(&s.from) {
            left.extend(s.pieces.iter().copied());
        }
    }
    for (f, origins) in &c.faces.created {
        walk.steps(1 + origins.as_slice().len())?;
        if origins.iter().any(from) {
            left.insert(*f);
        }
    }
    left.extend(walls.iter().filter(|f| !gone.contains(f)));
    Ok(left)
}

/// The body without the features, and its changes from the body.
struct Bare {
    body: Brep,
    changes: Changes,
}

/// What a boss puts back: the body, and its changes from the part.
struct Kit {
    body: Brep,
    changes: Changes,
}

/// Marks an entity that was taken off with its boss before the blend, so that the changes put together step
/// by step still name it when the boss is back ([`named_again`]).
const TAKEN_OFF: scx_brep::Operand = scx_brep::Operand::from_raw(1);

/// `changes` with what is marked [`TAKEN_OFF`] named as the body's own again: a boss's face, edge or vertex
/// was removed and what is left of it came back, as pieces of it. `body` is what the changes made. Every entry
/// and origin is paid for before it is read.
///
/// # Errors
///
/// A spent budget and a stop.
fn named_again(changes: Changes, body: &Brep, walk: &mut Walk<'_>) -> Result<Changes, InsertError> {
    fn marked<I>(c: &scx_brep::EntityChanges<I>, walk: &mut Walk<'_>) -> Result<bool, InsertError> {
        let lists = (c.created.iter().map(|(_, os)| os.as_slice()))
            .chain(c.merged.iter().map(|m| m.taken.as_slice()));
        for list in lists {
            walk.step()?;
            for o in list {
                walk.step()?;
                if matches!(o, Origin::Operand(TAKEN_OFF, _)) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
    let any = marked(&changes.faces, walk)?
        || marked(&changes.edges, walk)?
        || marked(&changes.vertices, walk)?;
    if !any {
        return Ok(changes);
    }
    let named = changes.map_operand_origins_by(
        |op, e, pay| {
            pay(1)?;
            Ok(if op == TAKEN_OFF {
                vec![Origin::of(e).unwrap_or(Origin::Free)]
            } else {
                Vec::new()
            })
        },
        |n| walk.steps(n),
    )?;
    // the splits follow from the origins
    named.then_by(Changes::default(), body, |o| o, |n| walk.steps(n))
}

impl Kit {
    /// What of `body` the tool's entity `e` stands for: the entities it came from, by the round's names where
    /// it left them (`live`), else as [`TAKEN_OFF`], those of the boss. A part less its bosses may have ids of its own, which name nothing here.
    fn stands_for(&self, body: &Brep, e: Entity, live: impl Fn(Entity) -> Origin) -> Vec<Origin> {
        let ours = |e: Entity| {
            let has = match e {
                Entity::Face(x) => body.face(x).is_some(),
                Entity::Edge(x) => body.edge(x).is_some(),
                Entity::Vertex(x) => body.vertex(x).is_some(),
                _ => false,
            };
            match live(e) {
                _ if !has => Origin::Free,
                Origin::Free => Origin::Operand(TAKEN_OFF, e),
                o => o,
            }
        };
        match self.named(e) {
            Some(os) => os
                .iter()
                .map(|o| match o {
                    Origin::Face(x) => ours(Entity::Face(*x)),
                    Origin::Edge(x) => ours(Entity::Edge(*x)),
                    Origin::Vertex(x) => ours(Entity::Vertex(*x)),
                    _ => Origin::Free,
                })
                .collect(),
            None => vec![ours(e)],
        }
    }

    /// The origins of the tool's entity `e`, where the tool's making made it.
    fn named(&self, e: Entity) -> Option<&scx_brep::Origins> {
        match e {
            Entity::Face(x) => self.changes.faces.origins(x),
            Entity::Edge(x) => self.changes.edges.origins(x),
            Entity::Vertex(x) => self.changes.vertices.origins(x),
            _ => None,
        }
    }
}

/// `body` with the bosses of `kept` gone and its cuts there, by the body's ids: `bare`, `body`
/// without any feature, where none is a cut.
///
/// # Errors
///
/// [`InsertError::Kept`] where the bosses' faces are not deleted.
fn without_bosses(
    body: &Brep,
    bare: &Brep,
    kept: &Kept,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let bosses = || kept.features.iter().filter(|f| f.column.is_some());
    let Some(first) = bosses().next() else {
        return Ok(bare.clone());
    };
    // and the bores in them, whose mouths are in their faces
    let own: BTreeSet<FaceId> = bosses().flat_map(|f| f.faces.iter().copied()).collect();
    let goes = |f: &&Feature| f.column.is_some() || own.contains(&f.support);
    if kept.features.iter().all(|f| goes(&f)) {
        return Ok(bare.clone());
    }
    let gone: Vec<FaceId> = (kept.features.iter().filter(goes))
        .flat_map(|f| f.faces.iter().copied())
        .collect();
    match scx_local::delete_picks_alone(body, &gone, cx) {
        Ok(done) => Ok(done.body),
        Err(e) => Err(InsertError::Kept {
            face: first.support,
            cause: KeepError::Delete(e),
        }),
    }
}

/// The boss `carried` ([`carried_boss`]) above its support and, below it, what of `part` (the body
/// less its bosses) lies inside its sides, with the changes of its two steps from `part`, one after the other:
/// `carried` met with `part` grown by a block above the support that holds the boss. The block hides nothing of `carried`, and
/// the two operands share no wall, so where the drawing cut the boss's outline does not matter
/// (row `PF7357`). `held` holds `carried`.
///
/// # Errors
///
/// The block's and the Booleans'.
fn boss_and_under(
    part: &Brep,
    (carried, held): (&Brep, Extent3d),
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(Brep, [Changes; 2], u64), KeepError> {
    let since = cx.scratch.charged();
    // as little of the part beside the boss as its box leaves
    let spare = held.max_length() / 8.0;
    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for c in held.corners() {
        let w = c - frame.origin();
        for (s, axis) in span.iter_mut().zip([frame.x(), frame.y(), frame.z()]) {
            let at = w.dot(axis.into());
            grow(s, at - spare, at + spare);
        }
    }
    let [[x0, x1], [y0, y1], [_, top]] = span;
    let [a, b, c, d] = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[u, v]| Point2::new(u, v));
    let sides = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let rect = Region::new(sides, Vec::new(), cx.doc.resolution())
        .map_err(|e| KeepError::Make(e.into()))?;
    let up = Span::new(Length::from_mm(0.0), Length::from_mm(top));
    let block = noted(since, cx, |cx| extrude(&rect, frame, up, cx), |_| 0)
        .map_err(KeepError::Make)?
        .body;
    let grown = op(since, part, &block, BooleanOp::Union, cx).map_err(KeepError::Boolean)?;
    let met =
        op(since, &grown.body, carried, BooleanOp::Intersect, cx).map_err(KeepError::Boolean)?;
    let work = grown.report.work + met.report.work;
    Ok((met.body, [grown.changes, met.changes], work))
}

/// The edges between the body's face `support` and `walls`: the foot of a boss, or a mouth of a cut.
fn rim_of(body: &Brep, support: FaceId, walls: &[FaceId]) -> BTreeSet<scx_brep::EdgeId> {
    body.face(support)
        .into_iter()
        .flat_map(|s| s.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
        .filter(|e| e.fins().any(|fin| walls.contains(&fin.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// A place on a rim where one of its stretches ends: a vertex of it, or a cut within an edge of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Station {
    Vertex(scx_brep::VertexId),
    Cut(scx_brep::EdgeId, usize),
}

/// A part of a rim between two neighbouring cuts ([`at_rim`]), however short.
#[derive(Debug)]
struct Stretch<'a> {
    ends: [Station; 2],
    curve: &'a Curve,
    over: Extent1d,
    /// The solids proved to hold all of it, none where it is on none; `None` where that is not told.
    held: Option<BTreeSet<scx_brep::RegionId>>,
}

/// Which solids of a piece reach a rim ([`at_rim`]).
#[derive(Debug, Default)]
struct Reached<'a> {
    /// The solids that hold a stretch of the rim.
    joined: BTreeSet<scx_brep::RegionId>,
    /// The solids that meet the rim where no stretch of it is told to be theirs: one may only touch it
    /// in a point, or stand in the mouth on a corner.
    unsure: BTreeSet<scx_brep::RegionId>,
    /// Whether part of the rim was not told, which may be any solid's.
    unread: bool,
    /// All of the rim, in stretches.
    stretches: Vec<Stretch<'a>>,
    /// How far from what is held a place of the rim still is one with it.
    reach: f64,
}

impl Reached<'_> {
    /// The solid regions of `piece` that are not joined, `None` where one of them may be, or where none is
    /// known to be joined.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn apart(
        &self,
        piece: &Brep,
        walk: &mut Walk<'_>,
    ) -> Result<Option<Vec<scx_brep::RegionId>>, InsertError> {
        let apart = apart_from(piece, &self.joined, walk)?;
        walk.steps(apart.len())?;
        let told = !self.joined.is_empty()
            && !self.unread
            && !apart.iter().any(|r| self.unsure.contains(r));
        Ok((apart.is_empty() || told).then_some(apart))
    }

    /// Whether `solid` holds all of the rim: another question than whether it is joined, which one stretch
    /// tells. No stretch is on none or on others alone. Those not told, a rounding between two cuts of one
    /// place or what lies within the resolution of a corner, are taken together where they meet, over the
    /// rim's vertices too. Such a run has what is held at each end, and no more than twice the reach of
    /// travel between, by a bound from above ([`travel`]): every place of it is then within the reach of
    /// what is held. Otherwise, or where its travel has no bound, the rim is not held.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn covers(
        &self,
        solid: scx_brep::RegionId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let holds = |s: &Stretch<'_>| s.held.as_ref().map(|h| h.contains(&solid));
        if self.stretches.iter().any(|s| holds(s) == Some(false)) {
            return Ok(false);
        }
        let mut at: BTreeMap<Station, Vec<usize>> = BTreeMap::new();
        for (k, s) in self.stretches.iter().enumerate() {
            for end in s.ends {
                at.entry(end).or_default().push(k);
            }
        }
        let limit = 2.0 * self.reach;
        let mut seen: BTreeSet<usize> = BTreeSet::new();
        for (first, s) in self.stretches.iter().enumerate() {
            if s.held.is_some() || !seen.insert(first) {
                continue;
            }
            // the run of `first`, each stretch and each end of it looked at once
            let (mut run, mut length, mut bounded) = (vec![first], 0.0, false);
            while let Some(s) = run.pop().and_then(|k| self.stretches.get(k)) {
                let Some(l) = travel(s.curve, s.over, limit, budget, cx)? else {
                    return Ok(false);
                };
                length = round_up(length + l);
                if length > limit {
                    return Ok(false);
                }
                for end in s.ends {
                    let beside = at.remove(&end).unwrap_or_default();
                    if beside.len() == 1 {
                        // the rim ends there, with nothing held
                        return Ok(false);
                    }
                    for k in beside {
                        if self.stretches.get(k).is_some_and(|s| s.held.is_some()) {
                            bounded = true;
                        } else if seen.insert(k) {
                            run.push(k);
                        }
                    }
                }
            }
            if !bounded {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// How far `curve` travels over `over`, from above, `None` where that is not proved to be at most
/// `limit`: cut at its knots, a line and a circle in closed form. Every piece is charged before it is
/// made ([`Curve::length_up_to`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn travel(
    curve: &Curve,
    over: Extent1d,
    limit: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    use scx_curve::CurveError;
    use scx_num::error::ErrorKind;
    if over.max() <= over.min() {
        return Ok(Some(0.0));
    }
    match curve.length_up_to(over, limit, limit / 1024.0, budget, cx.stop) {
        Ok(bound) => Ok(bound.map(|b| b.upper)),
        Err(CurveError::Stopped) => Err(crate::carry_on::stopped(ErrorKind::Cancelled, cx)),
        Err(CurveError::Exhausted(_)) => Err(crate::carry_on::stopped(ErrorKind::Exhausted, cx)),
        // no bound: the rim is not told to be held
        Err(_) => Ok(None),
    }
}

/// Which solids of `piece` reach the edges `rim` of `body`: a solid is joined by a stretch of the rim,
/// never by a point of it, so what is told does not hang on where an edge of either is split. Each edge
/// of the rim is cut where an edge of the piece or the surface of one of its faces meets it. Between two
/// cuts it lies on one face of the piece, inside it, or on none, as its middle does; that it lies on a
/// face is proved along all of the stretch, and so is that it runs along an edge. Where an edge of that
/// face is not proved to be met only at the cuts, the stretch may leave the face unseen: it joins the
/// solid by its middle, and is not told to be held.
///
/// The work is `budget`'s, one for all of the rim.
///
/// # Errors
///
/// A spent budget or a stop, and where a point is not placed for a defect.
fn at_rim<'a>(
    body: &'a Brep,
    rim: &BTreeSet<scx_brep::EdgeId>,
    piece: &Brep,
    support: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Reached<'a>, InsertError> {
    let acc = |e: scx_brep::Edge<'_>| e.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    // the reach within which the two bodies' entities of these accuracies are one
    let near = |a: Accuracy, b: Accuracy| {
        let [x, y] = [body, piece].map(|b_| coincident(b_.resolution(), a, b).mm());
        x.max(y)
    };
    let beside = |e: scx_brep::Edge<'_>| -> Vec<scx_brep::RegionId> {
        e.fins()
            .filter_map(|fin| piece.face(fin.face))
            .flat_map(solids)
            .collect()
    };
    let mut got = Reached {
        reach: near(Accuracy::ZERO, Accuracy::ZERO),
        ..Reached::default()
    };
    // read once for all the rim, freed slots paid for
    let (edges, faces) = {
        let mut walk = Walk::new(budget, cx.stop);
        let edges = piece.edges_by(|n| walk.pay(n as u64))?;
        (edges, piece.faces_by(|n| walk.pay(n as u64))?)
    };
    for g in rim.iter().filter_map(|&g| body.edge(g)) {
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            continue;
        };
        let held = g.bounding_box();
        let mut cuts = vec![interval.min(), interval.max()];
        let mut shared: Vec<(Extent1d, Vec<scx_brep::RegionId>)> = Vec::new();
        // the edges that may meet this one elsewhere too
        let mut doubted: BTreeSet<scx_brep::EdgeId> = BTreeSet::new();
        for &e in &edges {
            cx.stop
                .check()
                .map_err(|s| crate::carry_on::stopped(s.kind(), cx))?;
            budget
                .charge(1)
                .map_err(|x| crate::carry_on::stopped(x.kind(), cx))?;
            let EdgeShape::Curve {
                curve: c,
                interval: over,
            } = e.shape()
            else {
                continue;
            };
            if let (Some(a), Some(b)) = (held, e.bounding_box())
                && a.are_disjoint(&b, 0.0)
            {
                continue;
            }
            let reach = near(acc(g), acc(e));
            let met = match curve.meetings(*interval, c, *over, reach, budget, cx.stop) {
                Ok(met) => met,
                Err(x) if crate::carry_on::stops(x.kind()) => {
                    return Err(crate::carry_on::stopped(x.kind(), cx));
                }
                Err(_) => {
                    got.unread = true;
                    doubted.insert(e.id());
                    continue;
                }
            };
            // two lines are near each other along one stretch at most, which is then all there is
            let lines = matches!((curve, c), (Curve::Line(_), Curve::Line(_)));
            let all = met.proved || lines && met.owed.is_none() && !met.meets.is_empty();
            if !all {
                doubted.insert(e.id());
                got.unsure.extend(beside(e));
            }
            for m in met.meets {
                match m {
                    Meeting::Overlap { over: [on, _], .. } => {
                        cuts.extend([on.min(), on.max()]);
                        if met.owed.is_none() {
                            shared.push((on, beside(e)));
                            got.joined.extend(beside(e));
                        } else {
                            got.unsure.extend(beside(e));
                        }
                    }
                    Meeting::Point { t: [on, _], .. } => {
                        cuts.push(on);
                        got.unsure.extend(beside(e));
                    }
                }
            }
        }
        for &f in &faces {
            cx.stop
                .check()
                .map_err(|s| crate::carry_on::stopped(s.kind(), cx))?;
            budget
                .charge(1)
                .map_err(|x| crate::carry_on::stopped(x.kind(), cx))?;
            if let (Some(a), Some(b)) = (held, f.bounding_box())
                && a.are_disjoint(&b, 0.0)
            {
                continue;
            }
            let Some(hits) = face_hits((curve, interval), f, piece.resolution(), budget, cx)?
            else {
                // no hits are told where the rim lies on the surface of a net: that is no doubt
                let reach = near(acc(g), f.accuracy().unwrap_or(Accuracy::ZERO));
                got.unread |= !lies_on((curve, interval), f, reach, budget, cx)?;
                continue;
            };
            for t in hits {
                cuts.push(t);
                // a touch inside the face, or where the rim goes through it: an edge or a corner there is
                // met above
                match placed(piece, curve.point(t), support, budget, cx)? {
                    Some(PointClass::On(Entity::Face(h))) => {
                        got.unsure
                            .extend(piece.face(h).into_iter().flat_map(solids));
                    }
                    Some(_) => {}
                    None => got.unread = true,
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let last = cuts.len().saturating_sub(1);
        let station = |k: usize| match k {
            0 => Station::Vertex(g.start().id()),
            k if k == last => Station::Vertex(g.end().id()),
            k => Station::Cut(g.id(), k),
        };
        for (k, (&lo, &hi)) in cuts.iter().zip(cuts.iter().skip(1)).enumerate() {
            let Some(over) = Extent1d::new(lo, hi) else {
                got.unread = true;
                continue;
            };
            let along: BTreeSet<_> = shared
                .iter()
                .filter(|(s, _)| s.min() <= lo && hi <= s.max())
                .flat_map(|(_, of)| of.iter().copied())
                .collect();
            let held = if along.is_empty() {
                // the rim's own end is no cut unless the piece is met there: it tells as the middle does
                // where that is within the resolution of a corner
                let mut looks = vec![0.5 * (lo + hi)];
                looks.extend(
                    [lo, hi]
                        .into_iter()
                        .filter(|t| *t == interval.min() || *t == interval.max()),
                );
                let mut held = None;
                for t in looks {
                    held = on_stretch(
                        (curve, t, [lo, hi]),
                        piece,
                        support,
                        &doubted,
                        near,
                        acc(g),
                        &mut got,
                        budget,
                        cx,
                    )?;
                    if held.is_some() {
                        break;
                    }
                }
                held
            } else {
                Some(along)
            };
            got.stretches.push(Stretch {
                ends: [station(k), station(k + 1)],
                curve,
                over,
                held,
            });
        }
    }
    Ok(got)
}

/// The solids that hold the stretch of `curve` between two neighbouring cuts, as its place at `t` tells,
/// none where it is on none; `None` where that does not tell it. What is learnt of who is joined goes to
/// `got`.
///
/// # Errors
///
/// As [`at_rim`].
#[allow(clippy::too_many_arguments)]
fn on_stretch(
    (curve, t, [lo, hi]): (&Curve, f64, [f64; 2]),
    piece: &Brep,
    support: FaceId,
    doubted: &BTreeSet<scx_brep::EdgeId>,
    near: impl Fn(Accuracy, Accuracy) -> f64,
    acc: Accuracy,
    got: &mut Reached<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<BTreeSet<scx_brep::RegionId>>, InsertError> {
    let beside = |e: scx_brep::Edge<'_>| -> Vec<scx_brep::RegionId> {
        e.fins()
            .filter_map(|fin| piece.face(fin.face))
            .flat_map(solids)
            .collect()
    };
    Ok(match placed(piece, curve.point(t), support, budget, cx)? {
        Some(PointClass::On(Entity::Face(f))) => {
            let Some(f) = piece.face(f) else {
                return Ok(None);
            };
            let reach = near(acc, f.accuracy().unwrap_or(Accuracy::ZERO));
            let proved = match Extent1d::new(lo, hi) {
                Some(over) => lies_on((curve, &over), f, reach, budget, cx)?,
                None => false,
            };
            if !proved {
                got.unsure.extend(solids(f));
                return Ok(None);
            }
            got.joined.extend(solids(f));
            let whole = !f.uses().any(|u| doubted.contains(&u.edge().id()));
            whole.then(|| solids(f).collect())
        }
        Some(PointClass::On(Entity::Edge(e))) => {
            got.unsure
                .extend(piece.edge(e).into_iter().flat_map(beside));
            None
        }
        Some(PointClass::In(r)) if piece.region(r).is_some_and(scx_brep::Region::is_solid) => {
            got.joined.insert(r);
            Some(BTreeSet::from([r]))
        }
        Some(PointClass::In(_)) => Some(BTreeSet::new()),
        Some(_) | None => {
            got.unread = true;
            None
        }
    })
}

/// Where the curve meets the surface of `face` over the face's box: its crossings and touches, and the ends
/// of what lies on it. `None` where that is not told.
///
/// # Errors
///
/// A spent budget or a stop.
fn face_hits(
    (curve, over): (&Curve, &Extent1d),
    face: scx_brep::Face<'_>,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<f64>>, InsertError> {
    let Some(uv) = face.uv_box() else {
        return Ok(None);
    };
    let hits = match intersect_curve(curve, over, face.surface(), &uv, res, budget, cx.stop) {
        Ok(hits) => hits,
        Err(e) if crate::carry_on::stops(e.kind()) => {
            return Err(crate::carry_on::stopped(e.kind(), cx));
        }
        Err(_) => return Ok(None),
    };
    // a piece across the start of a closed curve's turn runs on past its range
    let turn = core::f64::consts::TAU;
    let within = |t: f64| {
        let t = if t > over.max() && over.contains_value(t - turn, 0.0) {
            t - turn
        } else {
            t
        };
        t.clamp(over.min(), over.max())
    };
    Ok(Some(
        hits.into_iter()
            .flat_map(|h| match h {
                CurveSurfaceHit::Point { t, .. } => vec![within(t)],
                CurveSurfaceHit::Overlap { t } => vec![within(t.min()), within(t.max())],
            })
            .collect(),
    ))
}

/// Whether all of the curve over `over` is proved within `reach` of the surface of `face`.
///
/// # Errors
///
/// A spent budget or a stop.
fn lies_on(
    (curve, over): (&Curve, &Extent1d),
    face: scx_brep::Face<'_>,
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match curve_surface_gap(
        curve,
        over,
        face.surface(),
        Aim::near(reach),
        budget,
        cx.stop,
    ) {
        Ok(gap) => Ok(gap.upper() <= reach),
        Err(e) if crate::carry_on::stops(e.kind()) => Err(crate::carry_on::stopped(e.kind(), cx)),
        Err(_) => Ok(false),
    }
}

/// The solid regions of `past`, a boss and what its sides hold below it past the round, with an end or
/// a middle of an edge above the boss's support, whose plane goes through `o` square to `up`: nothing
/// but the boss is there.
fn above(past: &Brep, o: Point3, up: Vec3) -> BTreeSet<scx_brep::RegionId> {
    let zone = past.resolution().zone().mm();
    past.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [lo, hi] = [interval.min(), interval.max()];
                [lo, 0.5 * (lo + hi), hi]
                    .iter()
                    .any(|&t| (curve.point(t) - o).dot(up) > zone)
            }
            EdgeShape::Collapsed => false,
        })
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .filter_map(|f| past.face(f))
        .flat_map(solids)
        .collect()
}

/// The solid regions of `piece` that are none of `joined`.
///
/// # Errors
///
/// A spent budget and a stop.
fn apart_from(
    piece: &Brep,
    joined: &BTreeSet<scx_brep::RegionId>,
    walk: &mut Walk<'_>,
) -> Result<Vec<scx_brep::RegionId>, InsertError> {
    let solid = solid_regions(piece, walk)?;
    walk.steps(solid.len())?;
    Ok(solid.into_iter().filter(|r| !joined.contains(r)).collect())
}

/// The solid regions beside `face`.
fn solids(face: scx_brep::Face<'_>) -> impl Iterator<Item = scx_brep::RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|s| face.shell(s).region())
        .into_iter()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// Where the stretch of the rim that `p` was taken from lies against `body`, or the face it meets there:
/// an edge, a face or a region, never a vertex, whose reach says nothing of a stretch (row `PF10178`).
/// `None` where that is not told.
///
/// # Errors
///
/// A spent budget or a stop, and where the point is not placed for a defect.
fn placed(
    body: &Brep,
    p: Point3,
    support: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<PointClass>, InsertError> {
    let read =
        scx_bodyq::classify_witness_under(body, p, scx_num::cert::Proofs::Prove, budget, cx.stop);
    match read {
        Ok(at) => Ok(Some(at)),
        Err(e) => match e.kind() {
            kind @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                Err(crate::carry_on::stopped(kind, cx))
            }
            ErrorKind::Defect => Err(InsertError::Kept {
                face: support,
                cause: KeepError::Unbounded {
                    support,
                    why: Some(e),
                },
            }),
            _ => Ok(None),
        },
    }
}

/// Of `tool` ([`boss_and_under`]), the piece the boss stands on, the one that holds all of its foot
/// `rim` in `body`, and the work of telling: past a gap in the part the carried sides hold other pieces.
/// `None` where the foot is not all on one, or that is not told.
///
/// # Errors
///
/// A spent budget or a stop.
fn piece_at_foot(
    body: &Brep,
    tool: &Brep,
    rim: &[scx_brep::EdgeId],
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<(Option<Brep>, u64), InsertError> {
    let mut budget = cx.budget();
    if solid_regions(tool, &mut Walk::new(&mut budget, cx.stop))?.len() < 2 {
        return Ok((Some(tool.clone()), budget.used()));
    }
    let rim = rim.iter().copied().collect();
    let foot = at_rim(body, &rim, tool, support, &mut budget, cx)?;
    let mut held = foot.joined.iter();
    let one = match (held.next(), held.next()) {
        (Some(&one), None)
            if foot
                .apart(tool, &mut Walk::new(&mut budget, cx.stop))?
                .is_some()
                && foot.covers(one, &mut budget, cx)? =>
        {
            piece_paid(tool, one, &mut Walk::new(&mut budget, cx.stop), cx)?
        }
        _ => None,
    };
    Ok((one, budget.used()))
}

/// Whether the sides `walls` of `boss`, carried on, are proved to keep clear of each other but at
/// the edges they share, and none of them to turn over its own edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn sides_clear(boss: &Brep, walls: &[FaceId], cx: &mut Cx<'_>) -> Result<Clear, InsertError> {
    let of = |f: FaceId| walls.contains(&f);
    let loops = scx_check::loops_cross(boss, cx).map_err(crate::room::lift)?;
    let crossed = loops.list.iter().any(|f| match *f {
        Finding::LoopsCross { face, .. } | Finding::EdgesOverlap { face, .. } => of(face),
        _ => false,
    });
    if crossed {
        return Ok(Clear::Meet);
    }
    let mut unsure = loops.undecided.iter().any(|u| match *u {
        Undecided::LoopsCross { face, .. } => of(face),
        _ => true,
    });
    if walls.len() > 1 {
        let pairs: BTreeSet<_> = walls
            .iter()
            .flat_map(|&a| walls.iter().map(move |&b| (a, b)))
            .filter(|(a, b)| a < b)
            .collect();
        let met = scx_check::faces_cross_of(boss, &pairs, cx).map_err(crate::room::lift)?;
        if !met.list.is_empty() {
            return Ok(Clear::Meet);
        }
        unsure |= !met.undecided.is_empty();
    }
    Ok(if unsure { Clear::Unsure } else { Clear::Yes })
}

/// [`sides_clear`]'s answer.
enum Clear {
    /// Proved clear.
    Yes,
    /// Two sides meet, or one crosses itself.
    Meet,
    /// Not decided.
    Unsure,
}

/// `boss`, cut off at its foot by the face `cap`, with the pockets that open there filled: a bore
/// down to the support has its floor there, so its wall is no side to carry on, and what lies below
/// that floor stays with the rest under the boss. The filled boss is proved to hold all of the boss.
/// With what filled them, if any: the bore is open above its floor.
fn foot_filled(
    boss: Brep,
    cap: FaceId,
    s: &Slopes,
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<(Brep, FaceId, Option<Brep>), InsertError> {
    let since = cx.scratch.charged();
    let refuse = |cause| InsertError::Kept {
        face: support,
        cause,
    };
    let pockets: BTreeSet<FaceId> = boss
        .face(cap)
        .into_iter()
        .flat_map(|f| f.loops().collect::<Vec<_>>())
        .filter(|l| !l.uses().any(|u| s.rim.contains(&u.edge().id())))
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .filter_map(|e| boss.edge(e))
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .filter(|&f| f != cap)
        .collect();
    if pockets.is_empty() {
        return Ok((boss, cap, None));
    }
    let pockets: Vec<FaceId> = pockets.into_iter().collect();
    let filled = step(since, cx, |cx| {
        scx_local::delete_picks_alone(&boss, &pockets, cx)
    })
    .map_err(|e| refuse(s.open(support, Some(e))))?;
    let lost = op(since, &boss, &filled.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let cap = filled.changes.faces.kept(cap).first().copied();
    match cap {
        Some(cap) if solids_in(since, &lost.body, cx)? == 0 => {
            let plugs = op(since, &filled.body, &boss, BooleanOp::Subtract, cx)
                .map_err(|e| refuse(KeepError::Boolean(e)))?;
            Ok((filled.body, cap, Some(plugs.body)))
        }
        _ => Err(refuse(s.unsure(support))),
    }
}

/// A boss with its foot moved down ([`carried_boss`]).
struct Carried {
    body: Brep,
    /// The face it was cut off by.
    cap: FaceId,
    /// What fills the pockets that opened at its foot, above the support ([`foot_filled`]).
    plugs: Option<Brep>,
}

/// The boss with the sides `s` out of `alone` (the body's bosses, by the body's own ids), the
/// face it was cut off by moved down so far that its sides, each on its own surface, run past
/// `reach` below the foot, or to just short of where they come together.
fn carried_boss(
    alone: &Brep,
    s: &Slopes,
    frame: &Frame,
    reach: f64,
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Carried, InsertError> {
    let since = cx.scratch.charged();
    let refuse = |why| InsertError::Kept {
        face: support,
        cause: s.open(support, why),
    };
    let unsure = || InsertError::Kept {
        face: support,
        cause: s.unsure(support),
    };
    let boss = with_boss(alone, &s.walls, &Changes::default(), since, cx)?.ok_or_else(unsure)?;
    let cap = s
        .rim
        .iter()
        .filter_map(|&e| boss.edge(e))
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .find(|f| !s.walls.contains(f))
        .ok_or_else(|| refuse(None))?;
    let (boss, cap, plugs) = noted(
        since,
        cx,
        |cx| foot_filled(boss, cap, s, support, cx),
        |_| 0,
    )?;
    let past = reach * (1.0 + 1.0 / 8.0);
    let depth = s
        .meet
        .map_or(past, |meet| past.min(meet * (1.0 - 1.0 / 1024.0)));
    let up: Vec3 = frame.z().into();
    let down = scx_local::Motion::Translate(up * -depth);
    let moved = step(since, cx, |cx| {
        scx_local::move_faces_unread(&boss, &[cap], down, cx)
    })
    .map_err(|e| refuse(Some(e)))?;
    let cap = moved
        .changes
        .faces
        .kept(cap)
        .first()
        .copied()
        .ok_or_else(|| refuse(None))?;
    let walls: Vec<FaceId> = s
        .walls
        .iter()
        .flat_map(|&w| moved.changes.faces.kept(w))
        .collect();
    let zone = moved.body.resolution().zone().mm();
    // what the blend leaves of the sides ends within `reach`, short of the face moved down
    let used = depth.min(reach);
    let clear = reading(since, cx, |budget, cx| {
        for face in walls.iter().filter_map(|&w| moved.body.face(w)) {
            if !crate::side_strip::clear_of_itself(&face, frame, used, zone, budget, cx)? {
                return Ok(false);
            }
        }
        Ok(true)
    })?;
    if !clear {
        return Err(unsure());
    }
    match sides_clear(&moved.body, &walls, cx)? {
        Clear::Yes => Ok(Carried {
            body: moved.body,
            cap,
            plugs,
        }),
        Clear::Meet => Err(refuse(None)),
        Clear::Unsure => Err(unsure()),
    }
}

/// How far the fills of the rounds rolling on a through cut's support reach along its normal
/// (`fill`, from the support's plane), and which way that is (`sign`, `+1` along the frame's
/// `z`): [`blend_kept`]'s prism ends there on the fill's side (row PF5094); and where it ends
/// on the body's side (`inward`, behind the plane): past the cut's exit, short of any other
/// round's fill (row PF5607).
struct Heights {
    fill: f64,
    inward: f64,
    sign: f64,
}

/// [`Heights`] of `f`'s through cut, read in its frame: the blended body `at` and the body
/// `body` are moved into the frame (a rigid motion, kept exact) and the made faces and their
/// edges boxed there ([`scx_bodyq::tight_box`], certified), so a part turned in space gets the
/// same heights as unturned (a world box's corners, projected, reach up to its whole run
/// further). A constant round's fill lies between its made face and the edge it replaced (the
/// section's arc and the two tangents from the edge), so the hull of the two boxes holds it.
/// The fill's side is the support's outside, read from the body (the region in front of the
/// support's plane is not solid, the one behind it is): a round adding material there (a
/// concave edge's) stands on that side, one removing it (a convex edge's, rolling on the same
/// support) on the material's, and only the first holds fill the cut opens. The prism ends
/// at the hull's furthest reach on the outside (row PF5094, t2's mixed floor and step: a
/// round removing 18 beside one adding 16 must not turn the prism into the stock). Behind
/// the plane the prism must run through the cut's walls (the deleted cut is plugged in the
/// blend), so at least to their furthest reach there, the exit (their certified boxes).
/// Every other round's fill whose box meets the cut's footprint between the exit and the
/// fill's height must not be there, so one prism sections only the fills it is meant to;
/// else [`KeepError::OtherRound`] (the pin sections only those rounds' sheets, which a
/// prism cannot do there). Past the exit the prism runs through the body's own material
/// and air, which the blend leaves as they were, and ends halfway from the exit to the
/// nearest such fill wholly past it (row PF5607: the bore through the shelf between two
/// windows must not cut the lower window's floor round), or to the body's `reach`: clear of
/// both the exit and that fill, so no face of the prism's end lies on either.
///
/// A bore in a boss's top ([`bores`]) is read from that top, under the rounds rolling on the
/// boss's support: where their fill ends below the top the prism goes [`PAST_MOUTH`] zones
/// past it, and `None` says that the fill ends below the bore's floor, so nothing stands in it. That is so of a
/// boss `put_back` with its bores open; in one that stayed on the body the deletion filled the bore, and the prism
/// always goes.
/// The prism of a cut that leans along its own walls ([`Goes::Slanting`]) goes past the front of its walls' boxes at least:
/// its mouth may reach further out than the fill.
/// A hole in a round rolled onto ([`rolled`]) is read from its mouth: the prism always goes, past the front of
/// its walls' certified boxes, which hold the whole mouth.
///
/// # Errors
///
/// (`opens`: the cuts whose plugs the prism runs through on the outside too, a bore's other mouth
/// or one that lies whole in it, each with its healed exits: the prism then ends past those, in the
/// same way.)
///
/// [`KeepError::Unbounded`] where no round rolls on the support, a face or edge has no box,
/// the move does not finish, the support's two sides are both solid or both not (no outside
/// to read), no round reaches past the support's plane on its outside, or the cut's walls
/// do not reach behind it; and [`KeepError::OtherRound`] as above.
#[allow(clippy::too_many_arguments)]
fn fill_heights(
    body: &Brep,
    at: &Brep,
    (made, ending): (&[MadeFace], &BTreeMap<FaceId, BTreeSet<scx_brep::EdgeId>>),
    f: &Feature,
    exits: &[FaceId],
    opens: &[(&Feature, Vec<FaceId>)],
    (reach, put_back): (f64, bool),
    cx: &mut Cx<'_>,
) -> Result<Option<Heights>, KeepError> {
    let unbounded = |why: Option<BodyqError>| KeepError::Unbounded {
        support: f.support,
        why,
    };
    let Some(Through {
        frame,
        segs,
        blind,
        base,
        along,
        goes,
        behind: short,
        ..
    }) = &f.through
    else {
        return Err(unbounded(None));
    };
    let into = frame
        .to_affine()
        .inverse()
        .ok_or_else(|| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
    let moved = |b: &Brep, cx: &mut Cx<'_>| -> Result<Brep, KeepError> {
        let mut draft = b.edit();
        draft
            .transform(&into, cx.doc)
            .map_err(|_| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
        let (b, _) = draft
            .finish(cx.doc)
            .map_err(|_| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
        Ok(b)
    };
    let (at_in, body_in) = (moved(at, cx)?, moved(body, cx)?);
    // the hull of a round's made face and the edge it replaced, in the frame
    let hull_of = |m: &MadeFace, cx: &mut Cx<'_>| -> Result<Extent3d, KeepError> {
        let face = scx_bodyq::tight_box(&at_in, Entity::Face(m.face()), cx)
            .map_err(|e| unbounded(Some(e)))?;
        let edge = scx_bodyq::tight_box(&body_in, Entity::Edge(m.edge()), cx)
            .map_err(|e| unbounded(Some(e)))?;
        Ok(face.union(edge))
    };
    let rolls = |m: &MadeFace| {
        body.edge(m.edge())
            .is_some_and(|e| e.fins().any(|fin| fin.face == *base))
            // a boss's bore goes up through the fills that end on its support too
            || (*base != f.support
                && (ending.get(base)).is_some_and(|on| on.contains(&m.edge())))
    };
    let mut own: Option<Extent3d> = None;
    for m in made.iter().filter(|m| rolls(m)) {
        let b = hull_of(m, cx)?;
        own = Some(own.map_or(b, |o| o.union(b)));
    }
    let own = own.ok_or_else(|| unbounded(None))?;
    // the support's plane is the frame's z = 0, its normal the plane's own one way or the
    // other; the outside is the side whose region is not solid
    let support = body.face(f.support).ok_or_else(|| unbounded(None))?;
    let solid = |side: FaceSide| support.shell(side).region().is_solid();
    let front_out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => true,
        (true, false) => false,
        _ => return Err(unbounded(None)),
    };
    let sign = match (support.surface(), along) {
        // of a net proved a plane too
        (Surface::Plane(_) | Surface::Nurbs(_), Some(along)) => match (*along, front_out) {
            (true, true) | (false, false) => 1.0,
            _ => -1.0,
        },
        // a hole in a round rolled onto: its frame stands in the mouth and looks out ([`rolled`])
        (Surface::Cylinder(_), _) => 1.0,
        _ => return Err(unbounded(None)),
    };
    // the adding rounds' furthest reach on the outside: the boxes are certified, so this
    // bounds their fill; a removing round's box reaches no further out than its growth
    let fill = if sign > 0.0 {
        own.max().z
    } else {
        -own.min().z
    };
    let on_boss = *base != f.support;
    if !(fill.is_finite() && (fill > 0.0 || on_boss)) {
        return Err(unbounded(None));
    }
    // the cut's exit: the furthest reach behind the plane of its walls and of the healed
    // plug's far side, the faces the deletion grew over the cut (a ball's cap past the walls'
    // rim, row PF5607); whole faces' certified boxes, so the plug lies within it
    let behind = |b: Extent3d| if sign > 0.0 { -b.min().z } else { b.max().z };
    // and before it, the front of the same boxes
    let before = |b: Extent3d| if sign > 0.0 { b.max().z } else { -b.min().z };
    let (mut exit, mut front) = (0.0_f64, 0.0_f64);
    for &w in &f.faces {
        let b =
            scx_bodyq::tight_box(&body_in, Entity::Face(w), cx).map_err(|e| unbounded(Some(e)))?;
        exit = exit.max(behind(b));
        front = front.max(before(b));
    }
    // a blind cut ends at its own faces, all of them read above
    if exits.is_empty() && !*blind {
        return Err(unbounded(None));
    }
    for &g in exits {
        let b =
            scx_bodyq::tight_box(&at_in, Entity::Face(g), cx).map_err(|e| unbounded(Some(e)))?;
        exit = exit.max(behind(b));
    }
    if !(exit.is_finite() && exit > 0.0 && exit < reach) {
        return Err(unbounded(None));
    }
    // A mouth on a cylinder is not level: the prism clears all of it and what the deletion filled there. The
    // mouth is the walls' own edge, so it is within their certified boxes. The filled patch of the cylinder is
    // within the mouth: a ruling through any point of it goes out of it over the mouth both ways, and
    // along a ruling the height is linear, so no point of the patch is over the highest of the mouth.
    let on_round = matches!(support.surface(), Surface::Cylinder(_));
    if on_boss && put_back && !on_round && fill <= -exit {
        return Ok(None);
    }
    let fill = if on_boss {
        let mouth = if on_round { front } else { 0.0 };
        fill.max(mouth + PAST_MOUTH * body.resolution().zone().mm())
    } else if *goes == Goes::Slanting && front >= fill {
        // the mouth leans to the run, and its upper rim may lie past the fill: the run clears all of it
        front + PAST_MOUTH * body.resolution().zone().mm()
    } else {
        fill
    };
    // the same on the outside, for a bore's other mouth, whose plug the prism takes too
    let mut end = fill;
    for (g, healed) in opens {
        for &w in &g.faces {
            let b = scx_bodyq::tight_box(&body_in, Entity::Face(w), cx)
                .map_err(|e| unbounded(Some(e)))?;
            end = end.max(before(b));
        }
        for &h in healed {
            let b = scx_bodyq::tight_box(&at_in, Entity::Face(h), cx)
                .map_err(|e| unbounded(Some(e)))?;
            end = end.max(before(b));
        }
    }
    // every other round's fill over the footprint lies past the fill's height or wholly
    // past the exit, the nearest of the latter bounding the prism's inward end
    let mut foot = scx_num::extent2d::Hull2d::EMPTY;
    for s in segs {
        let b = s.bounds().ok_or_else(|| unbounded(None))?;
        foot.add_extent(b);
    }
    let foot = foot.finish().ok_or_else(|| unbounded(None))?;
    let mut clear = reach;
    let mut clear_out = reach;
    for m in made.iter().filter(|m| !rolls(m)) {
        let b = hull_of(m, cx)?;
        let over = b.min().x <= foot.x_max()
            && b.max().x >= foot.x_min()
            && b.min().y <= foot.y_max()
            && b.max().y >= foot.y_min();
        if !over {
            continue;
        }
        // along the outside's normal: `near` toward the body, `far` out
        let (near, far) = if sign > 0.0 {
            (b.min().z, b.max().z)
        } else {
            (-b.max().z, -b.min().z)
        };
        if far < -exit {
            clear = clear.min(-far);
        } else if near <= end {
            return Err(KeepError::OtherRound { face: m.face() });
        } else {
            clear_out = clear_out.min(near);
        }
    }
    let fill = if opens.is_empty() {
        fill
    } else {
        (end + clear_out) / 2.0
    };
    let inward = (exit + clear) / 2.0;
    let inward = short.map_or(inward, |b| inward.min(b));
    Ok(Some(Heights { fill, inward, sign }))
}

/// A Boolean's changes with each origin naming its tool (operand 1) replaced by what `of`
/// says that entity stands for, and the tool's coincidences dropped: the edit then names only
/// the body it edited.
pub(crate) fn operand_origins(mut c: Changes, of: impl Fn(Entity) -> Vec<Origin>) -> Changes {
    c.map_operand_origins(|op, e| if op.raw() == 1 { of(e) } else { Vec::new() });
    c
}

/// The made faces and corners carried across one step: a face kept stays, each piece cut from a
/// made face is made as it was, a face gone goes.
pub(crate) fn carry_made(
    made: &mut Vec<MadeFace>,
    corners: &mut [crate::MadeCorner],
    c: &Changes,
    out: &Brep,
) {
    let done = carry_made_by(made, corners, c, out, &mut |_| Ok::<_, Infallible>(()));
    let Ok(()) = done;
}

/// [`carry_made`], `pay` told of each entry of `c` and each face before it is read.
///
/// # Errors
///
/// The one `pay` gives; some of the corners may be carried then.
pub(crate) fn carry_made_by<E>(
    made: &mut Vec<MadeFace>,
    corners: &mut [crate::MadeCorner],
    c: &Changes,
    out: &Brep,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    let named =
        (made.iter().map(|m| m.face)).chain(corners.iter().flat_map(|c| c.faces().iter().copied()));
    let pieces = crate::made_corner::Pieces::of(named, c, pay)?;
    let mut next = Vec::with_capacity(made.len());
    for m in made.iter() {
        pay(1)?;
        if out.face(m.face).is_some() && !pieces.is_gone(m.face) {
            next.push(m.clone());
        }
        for &piece in pieces.from(m.face) {
            pay(1)?;
            let mut p = m.clone();
            p.face = piece;
            next.push(p);
        }
    }
    *made = next;
    for corner in corners {
        corner.carried_by(&pieces, out, pay)?;
    }
    Ok(())
}

impl scx_brep::Located for KeepError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Delete(c0) | Self::Mouth(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::OtherRound { face } | Self::Beside { face } => face.loci(),
            Self::OneOfRounds { support, edges } | Self::RoundsNotTold { support, edges, .. } => {
                [support.loci(), edges.loci()].concat()
            }
            Self::StandsInCut { support, face } => [support.loci(), face.loci()].concat(),
            Self::Others(_) | Self::Loose => Vec::new(),
            Self::SealedCut { edge, cut } => [edge.loci(), cut.loci()].concat(),
            Self::Unbounded { support, .. } => support.loci(),
            Self::MouthNotTold { support, other, .. } => [support.loci(), other.loci()].concat(),
            Self::Planes { edge } => edge.loci(),
            Self::GapUnder {
                support,
                edge,
                over,
            } => [
                support.loci(),
                edge.loci(),
                over.map_or_else(Vec::new, |f| f.loci()),
            ]
            .concat(),
            Self::SupportTaken { support, feature } => {
                [support.map_or_else(Vec::new, |f| f.loci()), feature.loci()].concat()
            }
            Self::BoreNotCarried {
                support,
                other,
                walls,
            } => [support.loci(), other.loci(), walls.loci()].concat(),
            Self::SidesDoNotClose { support, sides, .. }
            | Self::SidesNotTold { support, sides } => [support.loci(), sides.loci()].concat(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// A mouth that is not told keeps the kind of the plane Boolean's cause: only pieces that do not
    /// close are a defect.
    #[test]
    fn a_mouth_not_told_has_the_kind_of_its_cause() {
        let [support, other] = [1, 2].map(FaceId::from_raw);
        for (why, kind) in [
            (RegionBooleanError::Undecided, ErrorKind::Unsupported),
            (RegionBooleanError::GeneralCurve, ErrorKind::Unsupported),
            (RegionBooleanError::Pinched, ErrorKind::Unsupported),
            (RegionBooleanError::Defect, ErrorKind::Defect),
        ] {
            let cause = KeepError::MouthNotTold {
                support,
                other,
                why,
            };
            assert_eq!(cause.kind(), kind, "{why:?}");
        }
    }

    /// #2064: an edge of the mouth runs on the cylinder, between the two heights.
    /// Its whole arc has to clear both end rulings, even when both vertices do.
    #[test]
    fn a_rim_arc_stops_at_both_ends() {
        use core::f64::consts::{FRAC_PI_4, TAU};
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = plain.cx(&doc);
        let zone = doc.resolution().zone().mm();
        let at = Point3::new(0.0, 0.0, 10.0);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let circle = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(20.0), Sense::Forward).unwrap(),
        );
        for half in [FRAC_PI_4, 2.0 * FRAC_PI_4, 3.0 * FRAC_PI_4] {
            let end = |t| circle.point(t) - Vec3::Z * 10.0;
            let band = Band::rim_arc(
                Point3::ORIGIN,
                Vec3::Z,
                Vec3::X,
                end(-half),
                end(half),
                Point3::new(20.0, 0.0, 15.0),
            );
            let inside = |lo, hi| {
                let mut reach = Reach::of(&band);
                reaches(
                    &band,
                    (&circle, Extent1d::new(lo, hi).unwrap()),
                    (circle.point(lo), circle.point(hi)),
                    zone,
                    &mut reach,
                    &mut cx.budget(),
                    cx.stop,
                )
                .unwrap()
                .unwrap();
                band.holds(&reach, zone)
            };
            assert!(inside(-half + 0.01, half - 0.01));
            assert!(!inside(-half, 0.0));
            assert!(!inside(0.0, half));
            assert!(!inside(-half - 0.01, -half + 0.01));
            assert!(!inside(half - 0.01, half + 0.01));
            assert!(!inside(half - 0.01, TAU - half + 0.01));
        }
    }

    /// #4289: a plane cuts a cone on its side in a hyperbola or a parabola, and the loop of one is read as any other:
    /// its span across the strip is that of its points.
    #[test]
    fn a_hyperbola_and_a_parabola_are_read_across_a_strip() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = plain.cx(&doc);
        let zone = doc.resolution().zone().mm();
        let mm = Length::from_mm;
        let at = Frame::new(
            Point3::new(5.0, -3.0, 0.0),
            Vec3::Z,
            Vec3::new(1.0, 0.3, 0.0),
        )
        .unwrap();
        let hyperbola = scx_curve::Hyperbola::new(at, mm(0.4), mm(0.2), Sense::Forward).unwrap();
        let parabola = scx_curve::Parabola::new(at, mm(0.4), Sense::Forward).unwrap();
        for curve in [Curve::Hyperbola(hyperbola), Curve::Parabola(parabola)] {
            let [lo, hi] = [-0.9, 1.4];
            let across = |t: f64| curve.point(t).y;
            let (least, most) = (0..=4000)
                .map(|k| across(lo + (hi - lo) * f64::from(k) / 4000.0))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), y| {
                    (a.min(y), b.max(y))
                });
            // a strip between the wall at y 0 and a contact line at `foot`, which the curve is whole in or not
            let inside = |foot: f64| {
                let (a, b) = (Point3::ORIGIN, Point3::new(60.0, 0.0, 0.0));
                let foot = Point3::new(0.0, foot, 0.0);
                let band = Band::strip(a, b, Vec3::X, foot, Across::Whole);
                let mut reach = Reach::of(&band);
                reaches(
                    &band,
                    (&curve, Extent1d::new(lo, hi).unwrap()),
                    (curve.point(lo), curve.point(hi)),
                    zone,
                    &mut reach,
                    &mut cx.budget(),
                    cx.stop,
                )
                .unwrap()
                .expect("read");
                band.holds(&reach, zone)
            };
            assert!(most < 0.0, "{most}");
            assert!(inside(least - 0.01), "{curve:?}");
            assert!(!inside(least + 0.01), "{curve:?}");
        }
    }

    /// #2064: classify the real mouths just either side of the farthest point.
    /// Below it the contact crosses the mouth, so test the decision here without
    /// prescribing how the separate trim handles that crossing.
    #[test]
    fn a_drum_arc_takes_a_cut_only_after_passing_its_whole_mouth() {
        use core::f64::consts::FRAC_PI_2;
        use scx_surface::blend::Section;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let p = Point2::new;
        let rect = [p(0.0, -10.0), p(20.0, -10.0), p(20.0, 10.0), p(0.0, 10.0)];
        let sides = (0..4)
            .map(|i| Segment::line(rect[i], rect[(i + 1) % 4]))
            .collect();
        let section = Region::new(sides, vec![], doc.resolution()).unwrap();
        let on = Frame::new(Point3::new(-10.0, 0.0, -10.0), -Vec3::Z, Vec3::X).unwrap();
        let tool = |z| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let drill = scx_make::cylinder(&tool(2.0), mm(4.0), mm(12.0), cx)
            .unwrap()
            .body;
        let mut tools = vec![(drill, 14.0)];
        for (r, z) in [
            (10.0, 17.0),
            (9.0, 16.0),
            (8.0, 15.0),
            (6.0, 13.0),
            (4.0, 11.5),
        ] {
            let ball = scx_make::sphere(&tool(z), mm(r), cx).unwrap().body;
            let gap = fmath::hypot(10.0, z + 10.0) - 20.0;
            tools.push((ball, 10.0 + (r * r - gap * gap).sqrt()));
        }
        for quarters in 1..=3 {
            let turn = scx_make::Turn::Partial {
                from: 0.0,
                to: f64::from(quarters) * FRAC_PI_2,
            };
            let drum = scx_make::revolve(&section, &on, turn, cx).unwrap().body;
            for (cut, limit) in &tools {
                let body = boolean(&drum, cut, BooleanOp::Subtract, cx).unwrap().body;
                let rims: Vec<_> = body
                    .edges()
                    .filter(|e| {
                        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                        if (c.radius().mm() - 20.0).abs() < 1e-9)
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert_eq!(rims.len(), 2);
                for edge in rims {
                    for delta in [-0.01, 0.01] {
                        let ask = BlendAsk {
                            edges: vec![edge],
                            size: Size::Radius(mm(limit + delta)),
                            section: Section::Circle,
                        };
                        let kept =
                            ahead(&body, &[ask], crate::WallFoot::Stop, &mut cx.budget(), cx)
                                .unwrap()
                                .value
                                .kept;
                        assert_eq!(
                            kept.is_some(),
                            delta > 0.0,
                            "{quarters} quarters, {edge:?}, {limit} + {delta}"
                        );
                    }
                }
            }
        }
    }

    /// The prism over the polygon `p`, `high` along `up` from `at`.
    fn prism_of(p: &[[f64; 2]], at: Point3, up: Vec3, high: f64) -> Brep {
        let doc = scx_brep::Document::default();
        let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
        let segs = (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let to = Frame::new(at, up, Vec3::new(up.z, 0.0, -up.x)).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(high));
        let mut plain = scx_brep::op::PlainCx::new();
        extrude(&region, &to, span, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// The loops of the ends of the prism `b` along `up`, the lower first.
    fn ends_of(b: &Brep, up: Vec3) -> Vec<scx_brep::Loop<'_>> {
        let mut ends: Vec<_> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(s) => Vec3::from(s.frame().z()).cross(up).length() < 1e-6,
                _ => false,
            })
            .map(|f| f.loops().next().unwrap())
            .collect();
        let at = |l: &scx_brep::Loop<'_>| l.uses().next().unwrap().start().point().to_vec().dot(up);
        ends.sort_by(|a, b| at(a).total_cmp(&at(b)));
        ends
    }

    fn two(body: &Brep, mouths: [scx_brep::Loop<'_>; 2]) -> bool {
        two_cuts(body, mouths, 1e-5)
    }

    /// A ball beside a cylinder whose axis is given from a point ever farther down it (row PF9820, review
    /// 1325O): the true height, 0.00129 to 1e-7, is always held. Rounded, it read 0.00111 from 1.5 * 2^41.
    #[test]
    fn a_ball_s_height_over_a_cylinder_is_held_wherever_its_axis_is_given_from() {
        let z = Frame::new(Point3::ORIGIN, Vec3::new(1.0, 32.0, 0.0), Vec3::Z);
        let z = Vec3::from(z.unwrap().z());
        let centre = Point3::new(10.004_571_469_658_575, 0.0, 0.0);
        let home = over_cylinder(centre, Point3::ORIGIN, z, 10.0) + Ivl::from(0.0016);
        assert!(home.hi - home.lo < 1e-13, "{home:?}");
        assert!((home.mid() - 0.00129).abs() < 1e-7, "{home:?}");
        for k in [1.0, 1024.0, 1_073_741_824.0, 3_298_534_883_328.0] {
            let far = Point3::new(k, 32.0 * k, 0.0);
            let h = over_cylinder(centre, far, z, 10.0) + Ivl::from(0.0016);
            // the stored axis is a rounded one, so its line passes the origin by up to k * 32 * 2^-53
            let off = k * 32.0 * f64::EPSILON;
            assert!(h.lo <= home.hi + off && h.hi >= home.lo - off, "{k}: {h:?}");
            assert!(h.hi > 0.00128, "{k}: {h:?}");
        }
    }

    /// Mouths of straight prisms with one corner on one line, 3 up it, are not two cuts, and 3 across it they are,
    /// near home and far out, in either order.
    #[test]
    fn mouths_on_one_line_are_not_two_cuts_wherever_the_part_stands() {
        let tip = [[0.0, 0.0], [-1.0, 0.5], [-1.0, -0.5]];
        // a slanted prism is not made 2^39 out: its rounding is past the zone
        for (up, home) in [
            (Vec3::Z, 0.0),
            (Vec3::Z, 549_755_813_888.0),
            (Vec3::new(1.0, 0.0, 1.0), 0.0),
            (Vec3::new(1.0, 2.0, 3.0), 0.0),
            (Vec3::new(1.0, 2.0, 3.0), 1e4),
        ] {
            let p = Point3::new(home + 7.0, 0.0, home + 9.0);
            let unit = up.normalized().unwrap().as_vec();
            let across = Vec3::new(up.z, 0.0, -up.x).normalized().unwrap().as_vec();
            let told = |by: Vec3| {
                let made = [p, p + by].map(|at| prism_of(&tip, at, up, 1.0));
                let [a, b] = made.each_ref().map(|b| ends_of(b, unit)[0]);
                let found = two(&made[0], [a, b]);
                assert_eq!(found, two(&made[0], [b, a]), "{up:?} {home} {by:?}");
                found
            };
            assert!(!told(unit * 3.0), "{up:?} {home}");
            // the walls of a slanted prism are rounded each by itself and share no line exactly
            assert!(told(across * 3.0), "{up:?} {home}");
        }
    }

    /// The box `x` by `y` by `z`, each a least and a greatest, its long edges in y's end faces split at
    /// each of `at`.
    fn split_box(x: [f64; 2], y: [f64; 2], z: [f64; 2], at: &[f64]) -> Brep {
        let doc = scx_brep::Document::default();
        let low = [x[0]]
            .iter()
            .chain(at)
            .chain([&x[1]])
            .map(|&u| [u, y[0]])
            .collect::<Vec<_>>();
        let high = low.iter().rev().map(|p| [p[0], y[1]]).collect::<Vec<_>>();
        let p = [low, high].concat();
        let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
        let segs = (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let to = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        let mut plain = scx_brep::op::PlainCx::new();
        extrude(&region, &to, span, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// `boxes` as one body, and the rim of the mouth [0, 10] x [0, 4] at z 0 of a body whose top edges are
    /// split at each of `at`.
    fn over_a_mouth(
        at: &[f64],
        boxes: &[Brep],
    ) -> (Brep, BTreeSet<scx_brep::EdgeId>, FaceId, Brep) {
        let below = split_box([0.0, 10.0], [0.0, 4.0], [-1.0, 0.0], at);
        let top = below
            .faces()
            .find(|f| f.bounding_box().unwrap().min().z > -0.5)
            .unwrap()
            .id();
        let walls: Vec<_> = below
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .collect();
        let rim = rim_of(&below, top, &walls);
        assert_eq!(rim.len(), 4 + 2 * at.len(), "the rim is split");
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let piece = boxes.iter().cloned().reduce(|a, b| {
            boolean(&a, &b, BooleanOp::Union, &mut plain.cx(&doc))
                .unwrap()
                .body
        });
        (below, rim, top, piece.unwrap())
    }

    /// [`Reached::apart`] with all the budget it asks for.
    fn apart_of(got: &Reached<'_>, piece: &Brep) -> Option<Vec<scx_brep::RegionId>> {
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        got.apart(piece, &mut Walk::new(&mut free, &stop)).unwrap()
    }

    /// The solid of `piece` whose box holds `x`.
    fn solid_at(piece: &Brep, x: f64) -> scx_brep::RegionId {
        let holds = |f: &scx_brep::Face<'_>| {
            let b = f.bounding_box().unwrap();
            b.min().x < x && x < b.max().x
        };
        piece
            .faces()
            .find(holds)
            .into_iter()
            .flat_map(solids)
            .next()
            .unwrap()
    }

    /// A solid over a mouth is joined by a stretch of its rim, wherever an edge of either is split (row
    /// `PF9565`, review 1321D): with the rim split at 9 the second box's edges have their middles on the
    /// rim's vertices, and no edge of the rim has its middle on it. One clear of the mouth is apart; one
    /// that stands on a corner alone is not told, and neither is any where part of the rim is not read.
    #[test]
    fn a_solid_is_joined_by_a_stretch_of_the_rim_however_it_is_split() {
        let (y, z) = ([0.0, 4.0], [0.0, 1.0]);
        let first = || split_box([1.0, 3.0], y, z, &[]);
        let ask = |at: &[f64], other: Brep| {
            let (below, rim, top, piece) = over_a_mouth(at, &[first(), other]);
            let doc = scx_brep::Document::default();
            let mut plain = scx_brep::op::PlainCx::new();
            let cx = plain.cx(&doc);
            let mut budget = cx.budget();
            let got = at_rim(&below, &rim, &piece, top, &mut budget, &cx).unwrap();
            let one = solid_at(&piece, 2.0);
            assert!(budget.used() > 0 && !got.unread);
            assert!(!got.covers(one, &mut budget, &cx).unwrap());
            assert!(got.joined.contains(&one));
            // what it says of the solids, without the rim's own curves
            let told = Reached {
                joined: got.joined,
                unsure: got.unsure,
                unread: got.unread,
                stretches: Vec::new(),
                reach: got.reach,
            };
            (told, piece)
        };
        for rim in [
            &[][..],
            &[9.0],
            &[2.0],
            &[2.0, 9.0],
            &[8.75, 9.25],
            &[8.9, 9.0, 9.1],
        ] {
            for own in [&[][..], &[9.0], &[8.8, 9.1]] {
                let (got, piece) = ask(rim, split_box([8.75, 9.25], y, z, own));
                assert_eq!(got.joined.len(), 2, "{rim:?} {own:?}");
                assert_eq!(apart_of(&got, &piece), Some(vec![]), "{rim:?} {own:?}");
            }
            let (got, piece) = ask(rim, split_box([8.75, 9.25], y, [0.5, 1.0], &[]));
            assert_eq!(
                apart_of(&got, &piece),
                Some(vec![solid_at(&piece, 9.0)]),
                "{rim:?}"
            );
            // where nothing is told of a part of the rim, or no solid is known to be joined
            let unread = Reached {
                unread: true,
                ..got
            };
            assert_eq!(apart_of(&unread, &piece), None);
            assert_eq!(apart_of(&Reached::default(), &piece), None);
            // its corner alone on the rim, from outside the mouth
            let (got, piece) = ask(rim, split_box([10.0, 11.0], [4.0, 5.0], z, &[]));
            let other = solid_at(&piece, 10.5);
            assert!(
                got.unsure.contains(&other) && !got.joined.contains(&other),
                "{rim:?}"
            );
            assert_eq!(apart_of(&got, &piece), None, "{rim:?}");
        }
    }

    /// A solid whose face the rim passes through or touches, with no edge of it on the rim: through it is
    /// joined though the middle of the rim is clear of it, a touch is not told though it is at the middle.
    #[test]
    fn a_face_the_rim_goes_through_or_touches_is_no_edge_s_matter() {
        let first = || split_box([1.0, 3.0], [2.0, 4.0], [0.0, 1.0], &[]);
        let bar = {
            let doc = scx_brep::Document::default();
            let mut plain = scx_brep::op::PlainCx::new();
            let to = Frame::new(Point3::new(5.0, -1.0, 1.0), Vec3::Y, Vec3::X).unwrap();
            let mm = Length::from_mm;
            scx_make::cylinder(&to, mm(1.0), mm(2.0), &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let through = split_box([7.0, 8.0], [-1.0, 1.0], [-0.5, 1.0], &[]);
        for (other, x, joins) in [(through, 7.5, true), (bar, 5.0, false)] {
            for at in [&[][..], &[5.0], &[7.5], &[4.0, 6.5]] {
                let (below, rim, top, piece) = over_a_mouth(at, &[first(), other.clone()]);
                let doc = scx_brep::Document::default();
                let mut plain = scx_brep::op::PlainCx::new();
                let cx = plain.cx(&doc);
                let mut budget = cx.budget();
                let got = at_rim(&below, &rim, &piece, top, &mut budget, &cx).unwrap();
                let other = solid_at(&piece, x);
                assert_eq!(got.joined.contains(&other), joins, "{x} {at:?} {got:?}");
                assert!(joins || got.unsure.contains(&other), "{x} {at:?} {got:?}");
                let apart = apart_of(&got, &piece);
                assert_eq!(apart, joins.then(Vec::new), "{x} {at:?} {got:?}");
            }
        }
    }

    /// `body`, its vertex nearest `at` recording `d`.
    fn loosened(body: &Brep, at: Point3, d: f64) -> Brep {
        let v = body
            .vertices()
            .min_by(|a, b| a.point().distance(at).total_cmp(&b.point().distance(at)))
            .unwrap()
            .id();
        let mut draft = body.edit();
        draft.vertex_mut(v).unwrap().accuracy =
            Some(std::sync::Arc::new(scx_num::cert::Recorded {
                acc: Accuracy::new(Length::from_mm(d)).unwrap(),
                basis: scx_num::cert::Basis::Measured,
            }));
        let doc = scx_brep::Document::default();
        draft.finish(&doc).unwrap().0
    }

    /// A corner of wide accuracy says nothing of the rim that passes in its box (row `PF10178`): a box
    /// whose floor the rim runs under is joined, and a bar the rim touches is not told, as with the corner
    /// as built.
    #[test]
    fn a_loose_corner_beside_the_rim_hides_no_solid() {
        let first = || split_box([1.0, 3.0], [2.0, 4.0], [0.0, 1.0], &[]);
        let bar = {
            let doc = scx_brep::Document::default();
            let mut plain = scx_brep::op::PlainCx::new();
            let to = Frame::new(Point3::new(5.0, -1.0, 1.0), Vec3::Y, Vec3::X).unwrap();
            let mm = Length::from_mm;
            scx_make::cylinder(&to, mm(1.0), mm(2.0), &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let floor = split_box([8.75, 9.25], [-0.2, 1.0], [0.0, 1.0], &[]);
        let mut told = Vec::new();
        for (other, x, at, d) in [
            (floor, 9.0, Point3::new(8.75, -0.2, 0.0), 0.3),
            (bar, 5.0, Point3::new(6.0, -1.0, 1.0), 1.1),
        ] {
            let (below, rim, top, piece) = over_a_mouth(&[], &[first(), other]);
            for piece in [loosened(&piece, at, d), piece] {
                let doc = scx_brep::Document::default();
                let mut plain = scx_brep::op::PlainCx::new();
                let cx = plain.cx(&doc);
                let got = at_rim(&below, &rim, &piece, top, &mut cx.budget(), &cx).unwrap();
                let joined = got.joined.contains(&solid_at(&piece, x));
                told.push((joined, apart_of(&got, &piece)));
            }
        }
        // the floor is joined and nothing apart; of the bar neither is told
        let (floor, bar) = ((true, Some(vec![])), (false, None));
        assert_eq!(told, [floor.clone(), floor, bar.clone(), bar]);
    }

    /// A foot is held where one solid holds all of it, wherever it is split (row `PF9565`, review 1325G): an
    /// opening nine zones wide under it is seen in three parts of three zones as in one, one of two and a half
    /// zones too, where the middles of the parts are within the resolution of its sides. Under a foot held
    /// all along, the same splits tell nothing else.
    #[test]
    fn a_foot_is_held_where_one_solid_holds_all_of_it_however_it_is_split() {
        // the prism over `p` from -0.5 to 0.5, and a box clear of the mouth
        let ask = |p: &[[f64; 2]], at: &[f64]| {
            let doc = scx_brep::Document::default();
            let mut plain = scx_brep::op::PlainCx::new();
            let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
            let segs = (0..p.len())
                .map(|i| Segment::line(q(i), q(i + 1)))
                .collect();
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let to = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let mm = Length::from_mm;
            let under = extrude(
                &region,
                &to,
                Span::new(mm(-0.5), mm(0.5)),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body;
            let clear = split_box([15.0, 16.0], [0.0, 1.0], [0.0, 1.0], &[]);
            let (below, rim, top, piece) = over_a_mouth(at, &[under, clear]);
            let cx = &mut plain.cx(&doc);
            let one = solid_at(&piece, 2.0);
            let got = at_rim(&below, &rim, &piece, top, &mut cx.budget(), cx).unwrap();
            assert!(
                !got.unread && got.joined == BTreeSet::from([one]),
                "{at:?} {got:?}"
            );
            let rim: Vec<_> = rim.into_iter().collect();
            let foot = piece_at_foot(&below, &piece, &rim, top, cx).unwrap().0;
            let held = got.covers(one, &mut cx.budget(), cx).unwrap();
            assert_eq!(foot.is_some(), held, "{at:?}");
            held
        };
        let slit = |w: f64| {
            let (a, b) = (7.0, 7.0 + w);
            [
                [-1.0, -1.0],
                [a, -1.0],
                [a, 1.0],
                [b, 1.0],
                [b, -1.0],
                [11.0, -1.0],
                [11.0, 5.0],
                [-1.0, 5.0],
            ]
        };
        let whole = [[-1.0, -1.0], [11.0, -1.0], [11.0, 5.0], [-1.0, 5.0]];
        // its corners on the rim's, which is split close to one of them too
        let level = [[0.0, 0.0], [10.0, 0.0], [10.0, 4.0], [0.0, 4.0]];
        for at in [
            &[][..],
            &[7.000_03],
            &[7.000_03, 7.000_06],
            &[7.000_015],
            &[5.0],
        ] {
            assert!(!ask(&slit(9e-5), at), "{at:?}");
            assert!(ask(&whole, at), "{at:?}");
            assert!(ask(&level, at), "{at:?}");
        }
        assert!(ask(&level, &[0.000_012]) && ask(&level, &[9.999_988]));
        for at in [&[][..], &[7.000_012]] {
            assert!(!ask(&slit(2.5e-5), at), "{at:?}");
        }
    }

    /// Where a search for the places an edge meets the rim is not proved to give them all, a stretch on a
    /// face of that edge still joins the solid, by its middle, and is not told to be held.
    #[test]
    fn a_stretch_beside_an_edge_in_doubt_is_joined_and_not_held() {
        let piece = split_box([0.0, 10.0], [0.0, 4.0], [-1.0, 1.0], &[]);
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = plain.cx(&doc);
        let along = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let one = solid_at(&piece, 5.0);
        let of = |f: &scx_brep::Face<'_>, y: f64| {
            let b = f.bounding_box().unwrap();
            (b.min().y - y).abs() < 0.1 && (b.max().y - y).abs() < 0.1
        };
        for (y, holds) in [(0.0, false), (4.0, true)] {
            // the edges of the side the line is on, or of the one across from it
            let side = piece.faces().find(|f| of(f, y)).unwrap();
            let doubted: BTreeSet<_> = side.uses().map(|u| u.edge().id()).collect();
            let mut got = Reached::default();
            let held = on_stretch(
                (&along, 5.0, [2.0, 8.0]),
                &piece,
                side.id(),
                &doubted,
                |_, _| 1e-5,
                Accuracy::ZERO,
                &mut got,
                &mut cx.budget(),
                &cx,
            )
            .unwrap();
            assert!(got.joined.contains(&one), "{y}");
            assert_eq!(held.is_some(), holds, "{y}");
        }
    }

    /// One stretch of a rim: its two vertices by number, its curve and range, and whether the first region
    /// holds it, another one does (`Some(false)`), or it is not told.
    type Part<'a> = ([usize; 2], &'a Curve, [f64; 2], Option<bool>);

    /// Whether the first region holds a rim of `parts`.
    fn held_all(parts: &[Part<'_>], budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        let below = split_box([0.0, 10.0], [0.0, 4.0], [-1.0, 0.0], &[]);
        let v: Vec<_> = below.vertices().map(|v| Station::Vertex(v.id())).collect();
        let r: Vec<_> = below.regions().map(scx_brep::Region::id).collect();
        let stretches = parts.iter().map(|&(ends, curve, [lo, hi], held)| Stretch {
            ends: ends.map(|k| v[k]),
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            held: held.map(|own| BTreeSet::from([r[usize::from(!own)]])),
        });
        let got = Reached {
            stretches: stretches.collect(),
            reach: 1e-5,
            ..Reached::default()
        };
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        got.covers(r[0], budget, &plain.cx_stopping(&doc, stop))
    }

    /// [`held_all`] with no limit.
    fn held_free(parts: &[Part<'_>]) -> bool {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        held_all(parts, &mut budget, &stop).unwrap()
    }

    /// Stretches that are not told add up over the rim's vertices, one that others hold is not `solid`'s,
    /// and a run with nothing held at an end is no short way from anything.
    #[test]
    fn short_stretches_not_told_add_up() {
        let line = &Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let own = |a, b| ([a, b], line, [0.0, 5.0], Some(true));
        let open = |a, b, l: f64| ([a, b], line, [0.0, l], None);
        assert!(held_free(&[own(0, 1), open(1, 2, 1.9e-5), own(2, 0)]));
        assert!(!held_free(&[
            own(0, 1),
            open(1, 2, 1.5e-5),
            own(3, 0),
            open(2, 3, 1.5e-5)
        ]));
        // the third joins the two
        assert!(!held_free(&[
            open(0, 1, 9e-6),
            open(2, 3, 9e-6),
            open(1, 2, 9e-6),
            own(3, 0)
        ]));
        assert!(held_free(&[
            open(0, 1, 1.5e-5),
            own(1, 2),
            open(2, 3, 1.5e-5),
            own(3, 0)
        ]));
        assert!(!held_free(&[
            own(0, 1),
            ([1, 0], line, [0.0, 1e-9], Some(false))
        ]));
        // a short loop by itself, and one end of a run in the open
        assert!(!held_free(&[own(0, 0), open(1, 2, 1e-6), open(2, 1, 1e-6)]));
        assert!(!held_free(&[own(0, 1), open(1, 2, 1e-6)]));
    }

    /// What is not told is measured from above, so the answer does not hang on a split (row `PF9565`, review
    /// 1326X): an arc of 2.00003 zones whose chords are shorter than two, whole and in halves, and a line of
    /// three legs whose tip is five zones away though its ends are 1.8 apart. A little shorter, both are held.
    #[test]
    fn a_stretch_not_told_is_measured_from_above() {
        let zone = 1e-5;
        let to = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let circle = scx_curve::Circle::new(to, Length::from_mm(10.0 * zone), Sense::Forward);
        let circle = &Curve::Circle(circle.unwrap());
        let line = &Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let rest = ([2, 0], line, [0.0, 5.0], Some(true));
        for (angle, held) in [(0.200_003, false), (0.199_99, true)] {
            assert_eq!(
                held_free(&[([0, 2], circle, [0.0, angle], None), rest]),
                held,
                "{angle}"
            );
            let half = 0.5 * angle;
            let halves = [
                ([0, 1], circle, [0.0, half], None),
                ([1, 2], circle, [half, angle], None),
                rest,
            ];
            assert_eq!(held_free(&halves), held, "{angle} in halves");
        }
        for (tip, held) in [(5.0, false), (0.15, true)] {
            let points = [[0.0, 0.0], [0.15, tip], [0.3, 0.0], [1.8, 0.0]];
            let points = points.map(|[x, y]| [x * zone, y * zone, 0.0]).to_vec();
            let knots = vec![0.0, 0.0, 0.0625, 0.125, 1.0, 1.0];
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::<3>::new(knots, points, None).unwrap();
            let spline = &Curve::Nurbs(std::sync::Arc::new(n));
            assert_eq!(
                held_free(&[([0, 2], spline, [0.0, 1.0], None), rest]),
                held,
                "{tip}"
            );
            let parts = [
                ([0, 1], spline, [0.0, 0.0625], None),
                ([1, 2], spline, [0.0625, 1.0], None),
                rest,
            ];
            assert_eq!(held_free(&parts), held, "{tip} at its tip");
        }
    }

    /// A long chain not told is walked once: the work grows as the chain does, and it runs out or is stopped.
    #[test]
    fn a_chain_not_told_is_walked_once() {
        let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let below = split_box([0.0, 10.0], [0.0, 4.0], [-1.0, 0.0], &[]);
        let edge = below.edges().next().unwrap();
        let one = below.regions().next().unwrap().id();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut ask = |n: usize, limit: u64, stop: &Stop| {
            let at = |k: usize| Station::Cut(edge.id(), k);
            let part = |a, b, held| Stretch {
                ends: [at(a), at(b)],
                curve: &line,
                over: Extent1d::new(0.0, 1e-9).unwrap(),
                held,
            };
            let mut stretches: Vec<_> = (0..n).map(|k| part(k, k + 1, None)).collect();
            stretches.push(part(n, 0, Some(BTreeSet::from([one]))));
            let got = Reached {
                stretches,
                reach: 1e-5,
                ..Reached::default()
            };
            let mut budget = Budget::new(limit);
            let held = got.covers(one, &mut budget, &plain.cx_stopping(&doc, stop));
            (held, budget.used())
        };
        let go = Stop::new();
        let (held, used) = ask(1000, u64::MAX, &go);
        assert!(held.unwrap());
        assert_eq!(ask(2000, u64::MAX, &go).1, 2 * used);
        assert!(ask(1000, used, &go).0.unwrap());
        for limit in [0, used / 2, used - 1] {
            let got = ask(1000, limit, &go).0;
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
        go.set();
        let got = ask(1000, u64::MAX, &go).0;
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// One net of many spans not told, straight and wound: the work grows as its spans do, no piece is made
    /// past the allowance, and the allowance's end and a stop are errors, not a rim that is not held.
    #[test]
    fn a_net_of_many_spans_not_told_is_measured_in_proportion() {
        let line = &Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let rest = ([1, 0], line, [0.0, 5.0], Some(true));
        // a straight net of `n` spans of degree one, `length` long
        let straight = |n: u32, length: f64| {
            let at = |k: u32| f64::from(k) / f64::from(n);
            let knots = std::iter::once(0.0)
                .chain((0..=n).map(at))
                .chain([1.0])
                .collect();
            let points = (0..=n).map(|k| [length * at(k), 0.0, 0.0]).collect();
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::<3>::new(knots, points, None).unwrap();
            Curve::Nurbs(std::sync::Arc::new(n))
        };
        let ask = |curve: &Curve, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let rim = [([0, 1], curve, [0.0, 1.0], None), rest];
            (held_all(&rim, &mut budget, stop), budget.used())
        };
        let go = Stop::new();
        for n in [2000, 4000, 8000] {
            let (held, used) = ask(&straight(n, 1e-5), u64::MAX, &go);
            assert!(held.unwrap(), "{n}");
            assert_eq!(used, u64::from(n));
            let (held, used) = ask(&straight(n, 2.1e-5), u64::MAX, &go);
            assert!(!held.unwrap(), "{n}, too long");
            assert_eq!(used, u64::from(n));
        }
        // an arch of one span, which takes halvings: each is charged by itself
        let knots = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let points = [[0.0, 0.0], [0.0, 9e-6], [9e-6, 9e-6], [9e-6, 0.0]];
        let points = points.map(|[x, y]| [x, y, 0.0]).to_vec();
        let arch = scx_nurbs::NurbsCurve::<3>::new(knots.unwrap(), points, None).unwrap();
        let arch = Curve::Nurbs(std::sync::Arc::new(arch));
        for curve in [straight(2000, 1e-5), arch] {
            let (held, used) = ask(&curve, u64::MAX, &go);
            assert!(held.unwrap());
            assert!(used > 1);
            assert!(ask(&curve, used, &go).0.unwrap());
            for limit in [0, used / 2, used - 1] {
                let (got, _) = ask(&curve, limit, &go);
                assert!(
                    matches!(got, Err(InsertError::Exhausted(_))),
                    "{limit}: {got:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let got = ask(&curve, u64::MAX, &stop).0;
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        }
    }

    /// One allowance for all of a rim: spent is told from stopped.
    #[test]
    fn a_rim_s_search_runs_out_or_is_stopped() {
        let boxes = [[1.0, 3.0], [8.75, 9.25]].map(|x| split_box(x, [0.0, 4.0], [0.0, 1.0], &[]));
        let (below, rim, top, piece) = over_a_mouth(&[9.0], &boxes);
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let run = |limit: u64, stop: &Stop, plain: &mut scx_brep::op::PlainCx| {
            let cx = plain.cx_stopping(&doc, stop);
            let mut budget = Budget::new(limit);
            let got = at_rim(&below, &rim, &piece, top, &mut budget, &cx);
            (got.map(|g| g.joined.len()), budget.used())
        };
        let go = Stop::new();
        let (all, used) = run(u64::MAX, &go, &mut plain);
        assert_eq!(all.unwrap(), 2);
        assert_eq!(run(used, &go, &mut plain).0.unwrap(), 2);
        for limit in [0, used / 2, used - 1] {
            let got = run(limit, &go, &mut plain).0;
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
        go.set();
        let got = run(u64::MAX, &go, &mut plain).0;
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// Two needles that run off z by a few thousandths, one along its own length and one across the axes, move by
    /// more than their length over 1400. A piece of each below and one above, each closed at its far end, are what one cut
    /// leaves on either side of an open corner: not two, though their mouths lie apart seen along z. Nor is a piece
    /// below that stands upright told from the leaning one above.
    #[test]
    fn a_needle_that_leans_along_itself_is_one_cut() {
        let a = 0.0022 / core::f64::consts::SQRT_2;
        let c = ((1.0 + 2.0 * a * a) / (2.0 + 2.0 * a * a)).sqrt();
        let (d, h) = ((1.0 - c * c).sqrt(), 5.8e-6);
        for (up, needle) in [
            (
                Vec3::new(0.003, 0.0, 1.0),
                [[1.0, 0.0], [0.0, 0.002], [-1.0, 0.0], [0.0, -0.002]],
            ),
            (
                Vec3::new(a, a, 1.0),
                [[c, d], [-h * d, h * c], [-c, -d], [h * d, -h * c]],
            ),
        ] {
            let below = prism_of(&needle, Point3::ORIGIN, up, 100.0);
            let above = prism_of(&needle, Point3::ORIGIN + up * 1400.0, up, 100.0);
            let upright = prism_of(&needle, Point3::ORIGIN, Vec3::Z, 100.0);
            let unit = up.normalized().unwrap().as_vec();
            let (low, high) = (ends_of(&below, unit)[1], ends_of(&above, unit)[0]);
            let other = ends_of(&upright, Vec3::Z)[1];
            let place = |l| span(l, exact(Vec3::X), (Point3::ORIGIN, 1e-5), false).unwrap();
            assert!(apart(place(low), place(high)) && apart(place(other), place(high)));
            for (p, q) in [(low, high), (other, high)] {
                assert!(!two(&below, [p, q]) && !two(&below, [q, p]), "{up:?}");
            }
        }
    }

    /// A tool that jogs between its two ends, two ramps of it meeting neither: one cut, whatever its shoulder is off by, in
    /// either order, and with the caps written as nets.
    #[test]
    fn a_cut_that_jogs_between_its_mouths_is_not_two() {
        for dx in [0.0, 1e-14, 1e-13, 1e-12] {
            let jog = [
                [0.0, 0.0],
                [1.0, 1.0],
                [1.0 + dx, 2.0],
                [4.0, 3.0],
                [4.0, 5.0],
                [3.0, 6.0],
                [3.0, 4.0],
                [0.0, 3.0],
            ];
            let plain = prism_of(&jog, Point3::ORIGIN, Vec3::Z, 1.0);
            let sides: Vec<_> = plain
                .faces()
                .filter(|f| match f.surface() {
                    Surface::Plane(s) => Vec3::from(s.frame().z()).z.abs() < 0.5,
                    _ => false,
                })
                .map(scx_brep::Face::id)
                .collect();
            let nets = scx_bodyq::nurbs_twin(&plain, &sides).unwrap().body;
            for b in [&plain, &nets] {
                let ends: Vec<_> = b
                    .faces()
                    .filter(|f| match f.surface() {
                        Surface::Plane(s) => {
                            (0.6..0.8).contains(&Vec3::from(s.frame().z()).x.abs())
                        }
                        _ => false,
                    })
                    .map(|f| f.loops().next().unwrap())
                    .collect();
                let [p, q] = ends[..] else {
                    panic!("{} ends", ends.len())
                };
                assert!(!two(b, [p, q]) && !two(b, [q, p]), "{dx}");
            }
        }
    }

    /// Two prisms 0.01 apart are two cuts, and not where an edge of one may be off by as much.
    #[test]
    fn an_edge_that_is_loose_keeps_two_mouths_from_being_told() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let one = prism_of(&square, Point3::ORIGIN, Vec3::Z, 1.0);
        let other = prism_of(&square, Point3::new(1.01, 0.0, 3.0), Vec3::Z, 1.0);
        let far = ends_of(&other, Vec3::Z)[0];
        let mouth = ends_of(&one, Vec3::Z)[1];
        assert!(two(&one, [mouth, far]) && two(&one, [far, mouth]));
        let rim = mouth.uses().next().unwrap().edge().id();
        let side = one
            .edges()
            .find(|e| (e.end().point() - e.start().point()).z.abs() > 0.5)
            .unwrap()
            .id();
        for loose in [rim, side] {
            let (doc, mut draft) = (scx_brep::Document::default(), one.clone().into_draft());
            let record = scx_num::cert::Recorded {
                acc: Accuracy::new(Length::from_mm(0.02)).unwrap(),
                basis: scx_num::cert::Basis::Stated,
            };
            draft.edge_mut(loose).unwrap().accuracy = Some(std::sync::Arc::new(record));
            let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let mouth = ends_of(&b, Vec3::Z)[1];
            assert!(!two(&b, [mouth, far]) && !two(&b, [far, mouth]));
        }
    }

    /// A net of two rows, the second `by` from the first.
    fn swept(row: &[[f64; 3]], by: [f64; 3]) -> Surface {
        let moved = row
            .iter()
            .map(|p| [p[0] + by[0], p[1] + by[1], p[2] + by[2]]);
        let points: Vec<_> = row.iter().copied().chain(moved).collect();
        let points = scx_nurbs_surface::Net::new(2, row.len(), points).unwrap();
        let rows = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = |x: f64| vec![x; row.len()];
        let knots = [ends(0.0), ends(1.0)].concat();
        let knots = scx_nurbs::KnotVector::new(row.len() - 1, knots).unwrap();
        let net = scx_nurbs_surface::NurbsSurface::new(rows, knots, points, None).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    }

    /// The whole of a net on the unit square.
    fn unit() -> Option<Extent2d> {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)
    }

    fn net(s: Surface) -> std::sync::Arc<scx_nurbs_surface::NurbsSurface<3>> {
        match s {
            Surface::Nurbs(n) => n,
            _ => panic!("a net"),
        }
    }

    /// The plane through the origin square to `n`.
    fn flat(n: [f64; 3]) -> Surface {
        let n = Vec3::new(n[0], n[1], n[2]);
        let x = n.cross(Vec3::new(0.3, 0.5, 0.8));
        let at = Frame::new(Point3::ORIGIN, n, x * (1.0 / x.length())).unwrap();
        Surface::Plane(scx_surface::Plane::new(at))
    }

    /// The walls of a square hole along (0, 1, 1), the last leaning from it by the sine `off`.
    fn square_hole(off: f64) -> [Surface; 4] {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let side = [1.0, 0.0, 0.0];
        let up = [0.0, h, -h];
        [
            flat(side),
            flat(up),
            flat(side),
            flat([0.0, h + off * h, -h + off * h]),
        ]
    }

    fn told(walls: &[Surface], ahead: &FillAhead) -> Option<OwnLine> {
        let (stop, mut all) = (Stop::new(), Budget::unlimited());
        line_of(
            walls.iter(),
            Vec3::Z,
            ahead,
            1e-5,
            &mut Walk::new(&mut all, &stop),
        )
        .unwrap()
    }

    fn reach(ahead: &FillAhead, run: Vec3) -> f64 {
        let (stop, mut all) = (Stop::new(), Budget::unlimited());
        ahead.length(run, &mut Walk::new(&mut all, &stop)).unwrap()
    }

    /// From (0.25, 0.4, 0) along (0, 1, 1) a line is still in a cube of 10 at (0.25, 9.4, 9), 12.728 on. A wall that
    /// leans from it by 9e-7 is off by 1.15e-5 there, though by 9e-6 only after the cube's 10.
    #[test]
    fn a_run_aslant_through_a_box_is_longer_than_its_sides() {
        let cube = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let cube = prism_of(&cube, Point3::ORIGIN, Vec3::Z, 10.0);
        let run = Vec3::new(0.0, 1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        let ahead = FillAhead::whole(&cube);
        assert!(reach(&ahead, run) >= 9.0 * core::f64::consts::SQRT_2);
        assert!(diagonal(&cube) >= 300.0_f64.sqrt());
        assert!(told(&square_hole(9e-7), &ahead).is_none());
        let own = told(&square_hole(0.0), &ahead).unwrap();
        assert!((own.run - run).length() < 1e-15 && own.all_along);
        assert_eq!(own.far, reach(&ahead, own.run));
    }

    /// A floor 1 thick in a cube of 10 with a wall on it whose foot is a spline. Its fill is not read by its section, so
    /// it is bounded by the size asked and by the cube's diagonal: the same wall off by 9e-7 is a taper, for a round as
    /// for every chamfer.
    #[test]
    fn a_fill_on_a_spline_edge_is_bounded_by_its_size_and_the_body() {
        use scx_surface::blend::Section;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let p = Point2::new;
        let foot = Segment::Cubic {
            start: p(5.0, 0.0),
            c1: p(6.0, 3.0),
            c2: p(4.0, 7.0),
            end: p(5.0, 10.0),
        };
        let outline = vec![
            foot,
            Segment::line(p(5.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        ];
        let mm = Length::from_mm;
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let wall = extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(0.0), mm(10.0)),
            &mut cx,
        )
        .unwrap()
        .body;
        let floor = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let floor = prism_of(&floor, Point3::ORIGIN, Vec3::Z, 1.0);
        let body = boolean(&wall, &floor, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let level = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(s) => {
                Vec3::from(s.frame().z()).z.abs() > 0.5 && (s.frame().origin().z - 1.0).abs() < 1e-9
            }
            _ => false,
        };
        let support = body.faces().find(level).unwrap().id();
        let edge = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, .. } = e.shape() else {
                    return false;
                };
                matches!(curve, Curve::Nurbs(_)) && e.fins().any(|f| f.face == support)
            })
            .unwrap();
        let wall = (edge.fins().map(|f| f.face).find(|f| *f != support)).unwrap();
        let mouth =
            [[6.0, 0.4], [6.5, 0.4], [6.5, 0.9], [6.0, 0.9]].map(|[x, y]| Point3::new(x, y, 1.0));
        let run = Vec3::new(0.0, 1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        let angled = Chamfer::DistanceAngle {
            distance: mm(3.0),
            angle: 1.5,
            along: support,
        };
        let uneven = Chamfer::Distances {
            first: mm(1.0),
            second: mm(8.5),
            along: support,
        };
        assert_ne!(wall, support);
        for (size, section, rise) in [
            (Size::Radius(mm(8.0)), Section::Circle, 8.0),
            (Size::Radius(mm(1.0)), Section::Circle, 1.0),
            (Size::ChordWidth(mm(4.0)), Section::Chord, 8.0_f64.sqrt()),
            (Size::Chamfer(uneven), Section::Chord, 8.5),
            (Size::Chamfer(angled), Section::Chord, 3.0 * fmath::tan(1.5)),
        ] {
            let ask = BlendAsk {
                edges: vec![edge.id()],
                size,
                section,
            };
            let mut all = Budget::unlimited();
            let ahead = FillAhead::of(
                &body,
                support,
                mouth,
                core::slice::from_ref(&ask),
                &mut all,
                &cx,
            )
            .unwrap();
            let far = reach(&ahead, run);
            assert!(ahead.whole.is_none() && ahead.fills.len() == 1, "{ask:?}");
            assert!(far >= rise * core::f64::consts::SQRT_2, "{ask:?}: {far}");
            assert!(far >= 300.0_f64.sqrt(), "{ask:?}: {far}");
            assert!(told(&square_hole(9e-7), &ahead).is_none(), "{ask:?}");
            assert!(told(&square_hole(0.0), &ahead).is_some(), "{ask:?}");
        }
    }

    /// Every pair of walls, every wall a line is held against and every ruling of a net is paid for before it is read,
    /// also where the walls are parallel and give no line at all.
    #[test]
    fn the_lines_of_a_hole_s_walls_are_paid_for_and_stopped() {
        let cube = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let cube = prism_of(&cube, Point3::ORIGIN, Vec3::Z, 10.0);
        let ahead = FillAhead::whole(&cube);
        let round = |n: u32| -> Vec<Surface> {
            (0..n)
                .map(|i| {
                    let a = f64::from(i) * 2.0 * core::f64::consts::PI / f64::from(n);
                    flat([fmath::cos(a), fmath::sin(a), 0.0])
                })
                .collect()
        };
        let level = |n: usize| vec![flat([1.0, 0.0, 0.0]); n];
        let net = |n: u32| {
            let row: Vec<_> = (0..n)
                .map(|i| [f64::from(i), f64::from(i % 2), 0.0])
                .collect();
            vec![swept(&row, [0.0, 3.0, 4.0]); 2]
        };
        let per = u64::from(READ_PER_UNIT);
        // the pairs, and for the net each ruling against all of both
        let least = [
            (round(7), 0),
            (round(40), 40 * 39 / 2),
            (level(40), 40 * 39 / 2),
            (level(160), 160 * 159 / 2),
            (net(5), 2 * 5 * 10),
            (net(20), 2 * 20 * 40),
            ([level(3), net(9), round(5)].concat(), 0),
        ];
        for (i, (walls, reads)) in least.iter().enumerate() {
            let read = |w: &mut Walk<'_>| line_of(walls.iter(), Vec3::Z, &ahead, 1e-5, w);
            let (stop, mut all) = (Stop::new(), Budget::unlimited());
            let whole = read(&mut Walk::new(&mut all, &stop)).unwrap();
            let work = all.used();
            assert!(work * per >= *reads, "{i}: {work}");
            let mut exact = Budget::new(work);
            let again = read(&mut Walk::new(&mut exact, &stop)).unwrap();
            assert_eq!(again, whole, "{i}");
            for k in [0, 1, work / 2, work - 1] {
                let out = read(&mut Walk::new(&mut Budget::new(k), &stop));
                assert!(
                    matches!(out, Err(InsertError::Exhausted(_))),
                    "{i}: {k} of {work}"
                );
            }
            assert!(every_stop(read) > 1, "{i}");
            let set = Stop::new();
            set.set();
            let mut none = Budget::unlimited();
            let out = read(&mut Walk::new(&mut none, &set));
            assert!(
                matches!(out, Err(InsertError::Stopped)) && none.used() == 0,
                "{i}"
            );
        }
    }

    /// Between flat walls the stop is polled at every unit of the work, also while the fills are read for a length and
    /// while the lines that hold are compared at the end: 12 walls about one line give 66 lines along it, and all hold.
    #[test]
    fn the_fills_and_the_lines_that_hold_are_read_with_the_stop_polled() {
        let walls: Vec<_> = (0..12)
            .map(|i| {
                let a = f64::from(i) * core::f64::consts::PI / 12.0;
                flat([fmath::cos(a), fmath::sin(a), 0.0])
            })
            .collect();
        let used = |fills: u32| {
            let fill = |i: u32| FillSection {
                height: 1.0 + f64::from(i),
                beside: 0.0,
                flat: None,
            };
            let ahead = FillAhead {
                up: Vec3::Z,
                fills: (0..fills).map(fill).collect(),
                across: 10.0,
                whole: None,
            };
            let read = |w: &mut Walk<'_>| line_of(walls.iter(), Vec3::Z, &ahead, 1e-5, w);
            let (stop, mut all) = (Stop::new(), Budget::unlimited());
            assert_eq!(read(&mut Walk::new(&mut all, &stop)).unwrap(), None);
            assert_eq!(every_stop(read), all.used(), "{fills} fills");
            all.used()
        };
        // the normal and the 66 lines each read every fill
        let (few, many) = (used(16), used(64));
        assert_eq!(many - few, 67 * 48 / u64::from(READ_PER_UNIT));
    }

    /// The same from the body's own faces: a stop set before, and a budget of nothing, end it before a wall is read.
    #[test]
    fn a_hole_s_own_run_is_paid_for_from_its_first_wall() {
        let n = 24;
        let ring: Vec<_> = (0..n)
            .map(|i| {
                let a = f64::from(i) * 2.0 * core::f64::consts::PI / f64::from(n);
                [fmath::cos(a), fmath::sin(a)]
            })
            .collect();
        let up = Vec3::new(0.0, 0.6, 0.8);
        let post = prism_of(&ring, Point3::ORIGIN, up, 3.0);
        let along = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(s) => Vec3::from(s.frame().z()).dot(up).abs() < 0.5,
            _ => false,
        };
        let walls: BTreeSet<_> = post.faces().filter(along).map(scx_brep::Face::id).collect();
        assert_eq!(walls.len(), 24);
        let doc = scx_brep::Document::default();
        let ahead = FillAhead::whole(&post);
        let read = |budget: &mut Budget, stop: &Stop| {
            let mut plain = scx_brep::op::PlainCx::new();
            own_run(
                &post,
                &walls,
                Vec3::Z,
                &ahead,
                budget,
                &plain.cx_stopping(&doc, stop),
            )
        };
        let mut all = Budget::unlimited();
        let own = read(&mut all, &Stop::new()).unwrap().unwrap();
        assert!((own.run - up).length() < 1e-12 && own.all_along);
        let work = all.used();
        assert!(
            read(&mut Budget::new(work), &Stop::new())
                .unwrap()
                .is_some()
        );
        for k in [0, 1, work / 2, work - 1] {
            let out = read(&mut Budget::new(k), &Stop::new());
            assert!(matches!(out, Err(InsertError::Exhausted(_))), "{k}");
        }
        let (stop, mut none) = (Stop::new(), Budget::unlimited());
        stop.set();
        let out = read(&mut none, &stop);
        assert!(matches!(out, Err(InsertError::Stopped)) && none.used() == 0);
    }

    /// Every ruling of a net counts as it is, however far out it stands: 0.00036 to 1 off z at home and 2^35 up, where it is a
    /// few roundings long. Two rows in one place are no way to go on.
    #[test]
    fn a_net_s_rulings_are_read_as_they_are() {
        let to = (exact(Vec3::X), exact(Vec3::Z));
        for h in [0.0, 34_359_738_368.0] {
            let row = [[0.0, 0.0, h], [0.000_06, 0.5, h], [0.0, 1.0, h]];
            let n = net(swept(&row, [0.000_36, 0.0, 1.0]));
            let got = lean(&n, unit(), to).unwrap();
            assert!((got - 0.000_36).abs() < 1e-9, "{h}: {got}");
            assert!(lean(&n, unit(), (exact(Vec3::Y), to.1)).unwrap() < 1e-12);
            assert_eq!(lean(&n, unit(), (to.0, exact(Vec3::Y))), None);
        }
        let flat = net(swept(&[[0.0; 3], [1.0, 0.0, 0.0]], [0.0; 3]));
        assert_eq!(lean(&flat, unit(), to), None);
    }

    /// A smooth patch whose rulings at its control points go 1, -8/7 and 1 along x for one along z, and the one in the middle 16:
    /// they do not all go one way along z, so the steepest of them bounds nothing and the patch does not tell. Raised until they
    /// do, it tells, and holds every ruling; asked past its knots, where the basis goes negative, it does not.
    /// As stored and with its parameters swapped, along z and back.
    #[test]
    fn a_net_whose_rulings_turn_between_its_control_points_does_not_tell() {
        let patch = |mid: f64| {
            let low = [[0.0, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 1.0, 0.0]];
            let high = [[1.0, 0.0, 1.0], [1.0, 0.5, mid], [1.0, 1.0, 1.0]];
            let points = scx_nurbs_surface::Net::new(2, 3, [low, high].concat()).unwrap();
            let knots = |p: usize| {
                let ends = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
                scx_nurbs::KnotVector::new(p, ends).unwrap()
            };
            scx_nurbs_surface::NurbsSurface::new(knots(1), knots(2), points, None).unwrap()
        };
        let past = |lo, hi| Extent2d::from_bounds(0.0, lo, 1.0, hi);
        let turned = |b: Option<Extent2d>| {
            b.and_then(|b| Extent2d::from_bounds(b.y_min(), b.x_min(), b.y_max(), b.x_max()))
        };
        for run in [Vec3::Z, -Vec3::Z] {
            let to = (exact(Vec3::X), exact(run));
            let both = |mid: f64, uv: Option<Extent2d>| {
                let n = patch(mid);
                let got = lean(&n, uv, to);
                assert_eq!(got, lean(&n.swapped(), turned(uv), to), "{mid} {run:?}");
                got
            };
            assert_eq!(both(-0.875, unit()), None);
            // a ruling that stands still along z between two that go on
            assert_eq!(both(0.0, unit()), None);
            // in the middle 1 along x for 0.5625 along z
            let told = both(0.125, unit()).unwrap();
            assert!((8.0..8.000_001).contains(&told), "{told}");
            for uv in [past(-0.01, 1.0), past(0.0, 1.01), None] {
                assert_eq!(both(0.125, uv), None);
            }
        }
    }

    /// What of an edge has the loose record.
    #[derive(Clone, Copy, Debug)]
    enum LooseOn {
        Edge,
        End,
        Pcurve,
    }

    /// A flat face with a foot 0.01 past it beside it is no way out of the body, also where the foot's edges may be off by more than
    /// that. Without the foot it is one, unless an edge along it, its end or its pcurve on one face may be off by
    /// more than the zone, be it by half of it; an edge that stands clear of it all along may. The part as drawn and turned.
    #[test]
    fn a_face_with_a_loose_foot_beside_it_is_no_way_out() {
        let square = [[0.0, 0.0], [3.0, 0.0], [3.0, 1.0], [0.0, 1.0]];
        let foot = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, -0.01],
            [3.0, -0.01],
            [3.0, 1.0],
            [0.0, 1.0],
        ];
        for (up, acc) in [Vec3::X, Vec3::new(1.0, 2.0, 3.0)]
            .into_iter()
            .flat_map(|up| [0.02, 1.5e-5].map(|acc| (up, acc)))
        {
            let stand = |p: &[[f64; 2]]| prism_of(p, Point3::ORIGIN, up, 1.0);
            let record = || {
                Some(std::sync::Arc::new(scx_num::cert::Recorded {
                    acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
                    basis: scx_num::cert::Basis::Stated,
                }))
            };
            // the way of the drawing's y
            let y = up
                .cross(Vec3::new(up.z, 0.0, -up.x))
                .normalized()
                .unwrap()
                .as_vec();
            let lies = |e: scx_brep::Edge<'_>, at: f64| {
                let ends = [e.start(), e.end()].map(|v| v.point().to_vec().dot(y));
                ends.iter().all(|h| (h - at).abs() < 1e-9)
            };
            let told = |b: &Brep| {
                let base = |f: &scx_brep::Face<'_>| f.uses().all(|u| lies(u.edge(), 0.0));
                behind(b, b.faces().find(base).unwrap(), 1e-5)
            };
            let with = |b: &Brep, at: f64, part: LooseOn| {
                let pick: Vec<_> = (b.edges().filter(|e| lies(*e, at)))
                    .map(|e| (e.id(), e.start().id(), e.uses().next().unwrap().face().id()))
                    .collect();
                assert!(!pick.is_empty());
                let (doc, mut d) = (scx_brep::Document::default(), b.clone().into_draft());
                for (edge, end, face) in pick {
                    match part {
                        LooseOn::Edge => d.edge_mut(edge).unwrap().accuracy = record(),
                        LooseOn::End => d.vertex_mut(end).unwrap().accuracy = record(),
                        LooseOn::Pcurve => {
                            let loops = &mut d.face_mut(face).unwrap().loops;
                            let mut uses = loops.iter_mut().flat_map(|l| &mut l.uses);
                            uses.find(|u| u.edge == edge).unwrap().bound = record();
                        }
                    }
                }
                d.finish(&doc).map_err(|u| u.cause).unwrap().0
            };
            let (plain, footed) = (stand(&square), stand(&foot));
            assert!(told(&plain) && !told(&footed));
            for part in [LooseOn::Edge, LooseOn::End, LooseOn::Pcurve] {
                assert!(!told(&with(&footed, -0.01, part)), "{up:?} {acc} {part:?}");
                assert!(!told(&with(&plain, 0.0, part)), "{up:?} {acc} {part:?}");
                // an end's record holds for the whole of each edge there, the ones up from the face too
                let clear = told(&with(&plain, 1.0, part));
                assert_eq!(
                    clear,
                    !matches!(part, LooseOn::End),
                    "{up:?} {acc} {part:?}"
                );
            }
        }
    }

    /// An arc whose weights run over 2^120, cut to its last 32 of 2^60: the points computed for that piece lose the
    /// one that carries its bulge, so its place is that of all the stored ones, the same for the piece and its halves.
    #[test]
    fn the_place_of_an_uneven_arc_holds_its_bulge_however_it_is_cut() {
        let long = fmath::powi(2.0, 60);
        let knots = vec![-long, -long, -long, 0.0, 0.0, 0.0];
        let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
        let mouth = |lift: f64| {
            let xy = [[20.0, -2.0], [22.0, -1.5], [20.0, -1.0]];
            let points = xy.map(|[x, y]| [x, y, lift * y]).to_vec();
            let weights = Some(vec![long * long, long, 1.0]);
            let n = scx_nurbs::NurbsCurve::new(knots.clone(), points, weights).unwrap();
            Curve::Nurbs(std::sync::Arc::new(n))
        };
        let part = |c: &Curve, a: f64, b: f64, fine: bool| {
            curve_span(
                c,
                Extent1d::new(a, b).unwrap(),
                (exact(Vec3::X), Point3::ORIGIN),
                fine,
            )
        };
        let (floor, wall) = (mouth(0.0), mouth(-3.0));
        for fine in [false, true] {
            let whole = part(&floor, -32.0, 0.0, fine).unwrap();
            for (a, b) in [(-32.0, -1.0), (-1.0, 0.0)] {
                let half = part(&wall, a, b, fine).unwrap();
                assert!(half.hi >= 21.0 && whole.hi >= 21.0);
                assert!(!apart(whole, half) && !apart(half, whole));
            }
        }
        assert!(part(&floor, -1.0, 1.0, false).is_none());
    }

    /// A bore's mouth, square to it or slanted, turns by one whole turn about its axis, in one edge or in two
    /// halves whichever way each half's own curve runs, and by the same turn the other way with the loop.
    #[test]
    fn a_split_mouth_turns_as_the_whole_one() {
        use core::f64::consts::{PI, TAU};
        let mm = Length::from_mm;
        let to = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let seen = |p: Point3| Point2::new(p.x, p.y);
        for up in [1.0, -1.0] {
            let square = Frame::new(Point3::ORIGIN, Vec3::Z * up, Vec3::X).unwrap();
            // the plane z = x cuts the bore of 0.25 in an ellipse
            let slant = Frame::new(
                Point3::ORIGIN,
                Vec3::new(-1.0, 0.0, 1.0) * up,
                Vec3::new(1.0, 0.0, 1.0),
            )
            .unwrap();
            let r = 0.25;
            for (what, on) in [
                (
                    "square",
                    [Sense::Forward, Sense::Reversed]
                        .map(|s| Curve::Circle(scx_curve::Circle::new(square, mm(r), s).unwrap())),
                ),
                (
                    "slanted",
                    [Sense::Forward, Sense::Reversed].map(|s| {
                        let long = mm(r * core::f64::consts::SQRT_2);
                        Curve::Ellipse(scx_curve::Ellipse::new(slant, long, mm(r), s).unwrap())
                    }),
                ),
            ] {
                let turn = |k: usize, lo: f64, hi: f64, forward: bool| {
                    let over = Extent1d::new(lo, hi).unwrap();
                    // the uses join: each half runs from one end of the split to the other
                    let ends = [lo, hi].map(|t| seen(on[k].point(t)));
                    let turn =
                        turn_along((&on[k], &over), forward, Point2::ORIGIN, &to, &seen).unwrap();
                    (turn, if forward { ends } else { [ends[1], ends[0]] })
                };
                // the first half on a forward curve, the second on either
                for (k, lo, hi, second) in [(0, PI, TAU, true), (1, 0.0, PI, false)] {
                    for with in [true, false] {
                        let (whole, _) = turn(0, 0.0, TAU, with);
                        let (a, [a0, a1]) = turn(0, 0.0, PI, with);
                        let (b, [b0, b1]) = turn(k, lo, hi, second == with);
                        assert!((a1 - b0).length() < 1e-12 && (b1 - a0).length() < 1e-12);
                        let left = if with { up } else { -up };
                        assert!((whole - left * TAU).abs() < 1e-12, "{what} {whole}");
                        assert!((a + b - whole).abs() < 1e-12, "{what} {k} {with}: {a} {b}");
                    }
                }
            }
        }
    }

    /// A stepped hole from the top of a block goes with all its faces from mouth to mouth, unless an
    /// edge of it is asked: the far mouth's, whose other face sees a hole, or one between two walls
    /// below the floor, each of which is reached from the floor.
    #[test]
    fn a_stepped_hole_with_an_asked_edge_has_no_told_mouths() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at(0.0, 0.0, -20.0), [40.0, 30.0, 20.0].map(mm), &mut cx)
            .unwrap()
            .body;
        for round in [true, false] {
            let [wide, stem] = if round {
                [(0.5, -3.0, 4.0), (0.2, -21.0, 19.0)].map(|(r, z, h)| {
                    scx_make::cylinder(&at(20.0, 15.0, z), mm(r), mm(h), &mut cx)
                        .unwrap()
                        .body
                })
            } else {
                [(0.5, -3.0, 4.0), (0.2, -21.0, 19.0)].map(|(r, z, h)| {
                    let size = [2.0 * r, 2.0 * r, h].map(mm);
                    scx_make::block(&at(20.0 - r, 15.0 - r, z), size, &mut cx)
                        .unwrap()
                        .body
                })
            };
            let mut b = block.clone();
            for tool in [&wide, &stem] {
                b = boolean(&b, tool, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
            }
            let ends = |e: &scx_brep::Edge<'_>| [e.start().point().z, e.end().point().z];
            let inner = |e: &scx_brep::Edge<'_>| (e.start().point().x - 20.0).abs() < 1.0;
            let level = |z: f64| -> BTreeSet<_> {
                b.edges()
                    .filter(|e| inner(e) && ends(e).iter().all(|x| (x - z).abs() < 1e-9))
                    .map(scx_brep::Edge::id)
                    .collect()
            };
            let (rims, exit) = (level(0.0), level(-20.0));
            let faces_of = |edges: &BTreeSet<scx_brep::EdgeId>| -> BTreeSet<FaceId> {
                b.edges()
                    .filter(|e| edges.contains(&e.id()))
                    .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
                    .collect()
            };
            let support = b
                .faces()
                .find(|f| {
                    f.uses().count() > 4 && f.uses().all(|u| u.start().point().z.abs() < 1e-9)
                })
                .unwrap()
                .id();
            let mut walls = faces_of(&rims);
            walls.remove(&support);
            let ask = |asked: &BTreeSet<_>| {
                let cut = (&walls, &rims);
                let read = |w: &mut Walk<'_>| to_other_mouths(&b, support, cut, asked, w);
                // stopped at each unit of the walk and on each short grant
                alone::tests::at_every_unit(&|w| read(w).map(drop));
                read(&mut Walk::new(&mut Budget::unlimited(), &Stop::new())).unwrap()
            };
            let whole = ask(&BTreeSet::new()).unwrap();
            assert_eq!(whole.len(), if round { 3 } else { 9 });
            for e in &exit {
                assert_eq!(ask(&BTreeSet::from([*e])), None, "round {round}, far mouth");
            }
            let between: Vec<_> = b
                .edges()
                .filter(|e| inner(e) && ends(e).contains(&-20.0) && ends(e).contains(&-3.0))
                .filter(|e| e.fins().map(|n| n.face).collect::<BTreeSet<_>>().len() == 2)
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(between.len(), if round { 0 } else { 4 });
            for e in between {
                assert_eq!(ask(&BTreeSet::from([e])), None, "between two lower walls");
            }
        }
    }

    /// Of the loops of a bore that a smaller hole crosses, those at its two ends run round it and the
    /// holes in its wall do not.
    #[test]
    fn a_band_s_end_winds_and_a_hole_in_its_wall_does_not() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let low = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let mut b = scx_make::block(&low, [40.0, 30.0, 20.0].map(mm), &mut cx)
            .unwrap()
            .body;
        // its seam off the smaller hole's way, whose loop would else run along it
        let bore = Frame::new(Point3::new(20.0, 15.0, -21.0), Vec3::Z, Vec3::Y).unwrap();
        let across = Frame::new(Point3::new(-1.0, 15.0, -10.0), Vec3::X, Vec3::Y).unwrap();
        for (f, r, h) in [(&bore, 0.2, 22.0), (&across, 0.1, 42.0)] {
            let tool = scx_make::cylinder(f, mm(r), mm(h), &mut cx).unwrap().body;
            b = boolean(&b, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
        }
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 0.15))
            .unwrap();
        let mut holes = 0;
        for (l, record) in wall.loops().zip(&wall.record().loops) {
            let end = |z: f64| z.abs() < 1e-9 || (z + 20.0).abs() < 1e-9;
            let at_end = l.uses().filter(|u| end(u.start().point().z)).count();
            if at_end == 0 {
                holes += 1;
                assert!(!winds(record, wall.surface()));
            } else if record.is_outer(wall.surface()).is_none() {
                assert!(winds(record, wall.surface()));
            }
        }
        assert_eq!(holes, 2);
    }

    /// The block 40 x 30 x 20 under z = 0, with the outline `under`, in x from 20 and z, taken away
    /// for `half` to each side of y = 15.
    fn plate(under: &[[f64; 2]; 6], half: f64, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let low = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&low, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let at = Point3::new(20.0, 15.0 + half, 0.0);
        let across = Frame::new(at, -Vec3::Y, Vec3::X).unwrap();
        let p = |i: usize| Point2::new(under[i % 6][0], under[i % 6][1]);
        let sides = (0..6).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let under = extrude(&region, &across, Span::new(mm(0.0), mm(2.0 * half)), cx)
            .unwrap()
            .body;
        boolean(&block, &under, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    }

    /// A slot with a tongue left in its end, half a cone that narrows by 1.5e-5 for each unit down
    /// and so widens the slot, out through a sloping underside: the wall's corners move less than a
    /// zone, the middle of the tongue 8 of them. It is not inside the mouth's prism. With a straight
    /// tongue it is.
    #[test]
    fn a_cut_on_the_far_side_of_a_narrowing_cone_is_not_inside_its_mouth_s_prism() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let slope = [
            [-1.5, -20.5],
            [2.5, -20.5],
            [2.5, -13.5],
            [1.3, -13.5],
            [-0.03, -0.2],
            [-1.5, -0.2],
        ];
        let plate = plate(&slope, 1.0, &mut cx);
        let deep = Frame::new(Point3::new(20.0, 14.25, -14.0), Vec3::Z, Vec3::X).unwrap();
        let slot = scx_make::block(&deep, [1.2, 1.5, 15.0].map(mm), &mut cx)
            .unwrap()
            .body;
        let foot = Frame::new(Point3::new(20.0, 15.0, -14.0), Vec3::Z, -Vec3::X).unwrap();
        for straight in [false, true] {
            let tongue = if straight {
                scx_make::cylinder(&foot, mm(0.5), mm(15.0), &mut cx)
                    .unwrap()
                    .body
            } else {
                let radii = [0.5 - 14.0 * 1.5e-5, 0.5 + 1.5e-5].map(mm);
                scx_make::cone(&foot, radii, mm(15.0), &mut cx)
                    .unwrap()
                    .body
            };
            let tool = boolean(&slot, &tongue, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let b = boolean(&plate, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let near = |p: Point3| p.z.abs() < 1e-9 && (p.x - 20.6).abs() < 1.0;
            let rims: BTreeSet<_> = b
                .edges()
                .filter(|e| near(e.start().point()) && near(e.end().point()))
                .map(scx_brep::Edge::id)
                .collect();
            let walls: BTreeSet<_> = b
                .edges()
                .filter(|e| rims.contains(&e.id()))
                .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&f| match b.face(f).unwrap().surface() {
                    Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
                    _ => true,
                })
                .collect();
            assert_eq!((rims.len(), walls.len()), (6, 6));
            let footbox =
                Extent3d::hull([Point3::new(20.0, 14.25, 0.0), Point3::new(21.2, 15.75, 0.0)])
                    .unwrap();
            let top = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let cut = (&walls, &rims);
            let inside = cut_inside(&b, &walls, cut, (Vec3::Z, &top), footbox, 1e-5);
            assert_eq!(inside, straight);
        }
    }

    /// A hole of 0.5 whose walls widen by 1.5e-5 for each unit down, out through a sloping
    /// underside 0.5 deep on one side of it and 5.5 on the other. Its exit is one closed edge, 7.5e-6
    /// wider than the mouth at the shallow side and 8 zones at the deep one: it is not inside the
    /// mouth's prism whichever side its one vertex is on. Narrowing as much, it is.
    #[test]
    fn a_cone_that_widens_past_its_exit_s_vertex_is_not_inside_its_mouth_s_prism() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let top = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x).unwrap();
        let (mid, mid_y) = (20.0, 15.0);
        let slope = [
            [-1.5, -21.0],
            [1.5, -21.0],
            [1.5, -5.7],
            [0.54, -5.7],
            [-0.54, -0.3],
            [-1.5, -0.3],
        ];
        let plate = plate(&slope, 0.8, &mut cx);
        for grows in [1.5e-5, -1.5e-5] {
            for seam in [-1.0, 1.0] {
                let foot = Frame::new(Point3::new(mid, mid_y, -10.0), up, x * seam).unwrap();
                let radii = [0.5 + 10.0 * grows, 0.5 - 5.0 * grows].map(mm);
                let tool = scx_make::cone(&foot, radii, mm(15.0), &mut cx)
                    .unwrap()
                    .body;
                let b = boolean(&plate, &tool, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
                let wall: Vec<_> = b
                    .faces()
                    .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                    .collect();
                let [wall] = wall.as_slice() else {
                    panic!("one wall: {}", wall.len());
                };
                let rims: BTreeSet<_> = wall
                    .uses()
                    .map(scx_brep::Use::edge)
                    .filter(|e| {
                        [e.start(), e.end()]
                            .iter()
                            .all(|v| v.point().z.abs() < 1e-9)
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                let exit = wall.uses().map(|u| u.start().point().z).fold(0.0, f64::min);
                let depth = 3.0 + 2.5 * seam;
                assert!((exit + depth).abs() < 1e-3, "the exit's vertex at {exit}");
                let walls = BTreeSet::from([wall.id()]);
                let footbox = Extent3d::hull([
                    Point3::new(mid - 0.5, mid_y - 0.5, 0.0),
                    Point3::new(mid + 0.5, mid_y + 0.5, 0.0),
                ])
                .unwrap();
                let inside = cut_inside(&b, &walls, (&walls, &rims), (up, &top), footbox, 1e-5);
                assert_eq!(inside, grows < 0.0, "growing {grows}, seam at {seam}");
            }
        }
    }

    /// Row PF7002: a boss with an arm out over the block's edge whose end hangs 1 below the block's
    /// top does not stand above it, however the part is turned; one whose arm ends 1 above does, and
    /// so does a cylinder leaning 3 in 4, whose face's box dips below. (The footprint's box, turned,
    /// reaches 3 below the top, and was the allowance.)
    #[test]
    fn a_boss_below_its_support_is_told_from_one_above_however_the_part_is_turned() {
        let h = 0.5_f64.sqrt();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        for (z, x) in [
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(h, 0.0, h), Vec3::new(0.0, -1.0, 0.0)),
            (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0)),
        ] {
            let y = z.cross(x);
            let at = |p: [f64; 3]| Point3::new(0.0, 0.0, 0.0) + x * p[0] + y * p[1] + z * p[2];
            let mut prism = |f: &Frame, pts: &[[f64; 2]], span: [f64; 2]| {
                let p = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
                let segs = (0..pts.len())
                    .map(|i| Segment::line(p(i), p(i + 1)))
                    .collect();
                let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
                extrude(&region, f, Span::new(mm(span[0]), mm(span[1])), &mut cx)
                    .unwrap()
                    .body
            };
            let foot = Frame::new(at([0.0, 0.0, 10.0]), z, x).unwrap();
            let block = prism(
                &foot,
                &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
                [-10.0, 0.0],
            );
            let side = Frame::new(at([17.0, 0.0, 10.0]), x, y).unwrap();
            let mut arm = |end: f64| {
                let outline = [
                    [1.5, -3.0],
                    [7.5, -3.0],
                    [7.5, 8.0],
                    [-9.0, 8.0],
                    [-9.0, end],
                    [-3.0, end],
                    [-3.0, 4.0],
                    [1.5, 4.0],
                ];
                prism(&side, &outline, [0.0, 6.0])
            };
            let (below, above) = (arm(-1.0), arm(1.0));
            let axis = Frame::new(at([20.0, 2.7, 7.6]), y * 0.6 + z * 0.8, x).unwrap();
            let leaning = scx_make::cylinder(&axis, mm(2.4), mm(11.0), &mut cx)
                .unwrap()
                .body;
            for (boss, stands) in [
                (below, Above::No),
                (above, Above::Yes),
                (leaning, Above::Yes),
            ] {
                let body = boolean(&block, &boss, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
                let along = |p: Point3| (p - at([0.0; 3])).dot(x);
                // the block's own faces reach its corners
                let faces: Vec<FaceId> = body
                    .faces()
                    .filter(|f| {
                        f.uses()
                            .all(|u| (1.0..39.0).contains(&along(u.start().point())))
                    })
                    .map(scx_brep::Face::id)
                    .collect();
                let rims: BTreeSet<_> = body
                    .edges()
                    .filter(|e| {
                        let on = e.fins().filter(|n| faces.contains(&n.face)).count();
                        on == 1 && e.fins().count() == 2
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert!(!faces.is_empty() && !rims.is_empty());
                let mut budget = cx.budget();
                assert_eq!(
                    stands_above(&body, &faces, &rims, &foot, &mut budget, &cx),
                    Ok(stands),
                    "up {z:?}"
                );
            }
        }
    }

    /// A ring torus of radii 10000 and 2.5 about `(1, 1, 1)`, `up` its axis or 1e-7 off it: the
    /// lowest point is on the tube at the height `-R p - r`, the frame turned any way about the axis.
    #[test]
    fn a_torus_s_lowest_point_is_on_it_however_little_it_tilts() {
        let (big, small) = (10_000.0, 2.5);
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let tilted = Vec3::new(
            0.577_350_339_900_301,
            0.577_350_198_478_944_9,
            0.577_350_269_189_623,
        );
        for x in [
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(0.3, 0.5, -0.8),
            Vec3::new(-2.0, 1.0, 1.0),
        ] {
            let f = Frame::new(Point3::new(0.0, 0.0, 0.0), axis, x).unwrap();
            let mm = Length::from_mm;
            let t = Surface::Torus(
                scx_surface::Torus::new(f, mm(big), mm(small), Sense::Forward).unwrap(),
            );
            for up in [axis, Vec3::from(f.z()), tilted, Vec3::new(0.0, 0.6, 0.8)] {
                let (p, rise) = lowest_point(&t, up).unwrap();
                let w = p.to_vec();
                let along = w.dot(axis);
                let off = fmath::hypot((w - axis * along).length() - big, along) - small;
                assert!(off.abs() < 1e-10, "{up:?}: {off} off the tube");
                let want = -big * up.cross(axis).length() - small;
                assert!((w.dot(up) - want).abs() < 1e-10, "{up:?}");
                assert!(rise < 1e-9);
            }
        }
    }

    /// Part of the tube's underside, 60 degrees each way from the lowest side and 0.1 round the
    /// tube: with the axis 1e-7 off the normal and the centre 2.50075 up, its middle dips 0.00025
    /// below the plane and all its edges stay above. With the axis along the normal the whole
    /// arc is level: under the plane whichever way the frame it was drawn in points.
    #[test]
    fn part_of_a_torus_s_lowest_circle_is_read_where_its_edges_are_not_below() {
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let tilted = Vec3::new(
            0.577_350_339_900_301,
            0.577_350_198_478_944_9,
            0.577_350_269_189_623,
        );
        let low = {
            let across = Vec3::new(1.0, -1.0, 0.0);
            across * -(1.0 / across.length())
        };
        let side = axis.cross(low);
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (big, small) = (10_000.0, 2.5);
        for (up, turn, high, stands) in [
            (tilted, 0.0, 2.500_75, Above::No),
            (tilted, 0.0, 2.501_35, Above::Yes),
            // the arc's middle half a turn, and a quarter, from the frame's own x
            (axis, core::f64::consts::PI, 2.499_9, Above::No),
            (axis, 0.5 * core::f64::consts::PI, 2.499_9, Above::No),
            (axis, 0.5 * core::f64::consts::PI, 2.500_1, Above::Yes),
        ] {
            let mid = low * fmath::cos(turn) + side * fmath::sin(turn);
            let part = underside(axis, mid, (big, small), &mut cx);
            let foot = Frame::new(Point3::new(0.0, 0.0, 0.0) - up * high, up, side).unwrap();
            let tube: Vec<FaceId> = part
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(tube.len(), 1);
            let mut budget = cx.budget();
            let read = stands_above(&part, &tube, &BTreeSet::new(), &foot, &mut budget, &cx);
            assert_eq!(read, Ok(stands), "{up:?} {turn} {high}");
        }
    }

    /// The lowest point in the face, at the floor to rounding, is not told from one below it: the
    /// floor a hair under its height is clear, one a hair over is not, and between them neither is said.
    #[test]
    fn a_lowest_point_at_the_floor_to_rounding_is_not_told() {
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let across = Vec3::new(1.0, -1.0, 0.0);
        let low = across * -(1.0 / across.length());
        let up = {
            // 1e-6 off the axis, so the least point is the arc's middle and well under its ends
            let leant = axis - low * 1e-6;
            leant * (1.0 / leant.length())
        };
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let part = underside(axis, low, (10_000.0, 2.5), &mut cx);
        let f = part
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap();
        let foot = Frame::new(Point3::new(0.0, 0.0, 0.0), up, axis.cross(low)).unwrap();
        let up: Vec3 = foot.z().into();
        let (p, rise) = lowest_point(f.surface(), up).unwrap();
        let height = p.to_vec().dot(up);
        assert!(rise > 0.0 && rise < 1e-9, "{rise}");
        for (by, want) in [
            (-2.0, Above::Yes),
            (-0.5, Above::Untold),
            (0.0, Above::Untold),
            (0.5, Above::Untold),
            (2.0, Above::No),
        ] {
            let mut budget = cx.budget();
            let floor = height + by * rise;
            let rims = BTreeSet::new();
            let read = edges_hold_above(&part, f.id(), &rims, &foot, floor, &mut budget, &cx);
            assert_eq!(read, Ok(want), "{by}");
        }
    }

    /// The piece of a ring torus's inside within 0.1 round the tube of its lowest circle, closed by a
    /// flat face above, 60 degrees each way from `mid` about `axis` through the origin.
    fn underside(axis: Vec3, mid: Vec3, (big, small): (f64, f64), cx: &mut Cx<'_>) -> Brep {
        let third = core::f64::consts::PI / 3.0;
        // the section's plane: x out from the axis, y along it
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), mid.cross(axis), mid).unwrap();
        let (s, c) = (small * fmath::sin(0.1), small * fmath::cos(0.1));
        let (a, b) = (Point2::new(big - s, -c), Point2::new(big + s, -c));
        let segs = vec![
            Segment::arc(Point2::new(big, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let region = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let turn = scx_make::Turn::Partial {
            from: -third,
            to: third,
        };
        scx_make::revolve(&region, &f, turn, cx).unwrap().body
    }

    /// Which bosses beside a rim's contact circle are the band's own, by how many zones the foot keeps
    /// inside the circle (1313C on row `PF9334`). One that touches it is told as one that crosses it:
    /// the band's on planes, the insert's where the bar's wall or the boss's is a net. Farther in than
    /// a zone it is whole in the band, and the band's on nets too.
    #[test]
    fn a_boss_that_touches_a_rims_contact_circle_is_told_as_one_across_it() {
        use scx_surface::blend::Section;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let zone = doc.resolution().zone().mm();
        let mut post = |x: f64, z: f64, r: f64, h: f64| {
            let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let [r, h] = [r, h].map(Length::from_mm);
            scx_make::cylinder(&f, r, h, &mut cx).unwrap().body
        };
        let bar = post(0.0, 0.0, 12.0, 24.0);
        let cases: Vec<_> = [-1000.0, -3.0, -1.0, 0.0, 0.99, 1.01, 3.0, 1000.0]
            .into_iter()
            .map(|k| (k, post(10.0 + k * zone, 21.0, 1.0, 6.0)))
            .collect();
        for (k, boss) in cases {
            let mut plain = scx_brep::op::PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let made = boolean(&bar, &boss, BooleanOp::Union, cx).unwrap().body;
            let sides = |low: bool| {
                let round = made.faces().find(|f| {
                    matches!(f.surface(), Surface::Cylinder(_))
                        && (f.bounding_box().unwrap().z_min() < 1.0) == low
                });
                let only = [round.unwrap().id()];
                scx_bodyq::nurbs_twin_of(&made, &only).unwrap().body
            };
            let (post, wall) = (sides(false), sides(true));
            let nets = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
            for (what, b) in [
                ("planes", &made),
                ("a net boss", &post),
                ("a net wall", &wall),
                ("nets", &nets),
            ] {
                let rim = b.edges().find(|e| {
                    e.start().point().z > 23.9
                        && e.start().point().z < 24.1
                        && e.fins()
                            .any(|f| b.face(f.face).unwrap().bounding_box().unwrap().z_min() < 1.0)
                });
                for (size, section) in [
                    (Size::Radius(Length::from_mm(3.0)), Section::Circle),
                    (
                        Size::Chamfer(Chamfer::Equal(Length::from_mm(3.0))),
                        Section::Chord,
                    ),
                ] {
                    let asks = [BlendAsk {
                        edges: vec![rim.unwrap().id()],
                        size,
                        section,
                    }];
                    let kept = ahead(b, &asks, crate::WallFoot::Stop, &mut cx.budget(), cx)
                        .unwrap()
                        .value
                        .kept;
                    let whole = k > 1.0;
                    assert_eq!(
                        kept.is_some(),
                        whole || what == "planes",
                        "{what} {k} {section:?}"
                    );
                }
            }
        }
    }

    /// A hole with a peg short of its mouth or level with it is told to keep behind its mouths by the
    /// faces alone, so an ordinary hole costs no Boolean; a peg out of either end is not. Every read is
    /// paid for before it is made, with the stop looked at.
    #[test]
    fn a_cut_nothing_stands_out_of_is_told_by_its_faces() {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let up =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mut op = |a: &Brep, b: &Brep, how| boolean(a, b, how, cx).unwrap().body;
        let slab = |z: f64, y: f64, size: [f64; 3]| {
            made::block(&up(0.0, y, z), size.map(mm), &doc)
                .unwrap()
                .body
        };
        let rod = |z: [f64; 2], r: f64| {
            let at = up(20.0, -4.0, z[0]);
            made::cylinder(&at, mm(r), mm(z[1] - z[0]), &doc)
                .unwrap()
                .body
        };
        let stand = op(
            &slab(0.0, -15.0, [40.0, 22.0, 9.0]),
            &slab(9.0, 0.0, [40.0, 7.0, 6.0]),
            BooleanOp::Union,
        );
        let blind = op(&stand, &rod([4.0, 12.0], 3.0), BooleanOp::Subtract);
        let open = op(&stand, &rod([-1.0, 12.0], 3.0), BooleanOp::Subtract);
        let mut bodies = vec![("a hole", blind.clone(), true), ("a bore", open, true)];
        for (what, top, behind) in [
            ("short", 7.0, true),
            ("level", 9.0, true),
            ("out", 9.1, false),
        ] {
            bodies.push((
                what,
                op(&blind, &rod([2.0, top], 1.5), BooleanOp::Union),
                behind,
            ));
        }
        for (what, body, behind) in bodies {
            let foot = body.edges().find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().y == 0.0 && v.point().z == 9.0)
            });
            let asks = [BlendAsk {
                edges: vec![foot.unwrap().id()],
                size: Size::Radius(mm(2.0)),
                section: scx_surface::blend::Section::Circle,
            }];
            let cx = &mut PlainCx::new();
            let cx = &mut cx.cx(&doc);
            let kept = ahead(&body, &asks, crate::WallFoot::Stop, &mut cx.budget(), cx)
                .unwrap()
                .value
                .kept
                .unwrap();
            let [cut] = &kept.features[..] else {
                panic!("{what}: {} features", kept.features.len());
            };
            let stop = Stop::new();
            let mut all = Budget::unlimited();
            let told = keeps_behind(&body, cut, &mut Walk::new(&mut all, &stop)).unwrap();
            assert_eq!(told, behind, "{what}");
            let paid = all.used();
            assert!(paid > 0, "{what}");
            let mut short = Budget::new(paid - 1);
            let ends = keeps_behind(&body, cut, &mut Walk::new(&mut short, &stop));
            assert!(matches!(ends, Err(InsertError::Exhausted(_))), "{what}");
            let stops = every_stop(|walk| keeps_behind(&body, cut, walk));
            assert!(stops > 1, "{what}: {stops}");
        }
    }

    /// A foot is on its wall up to one resolution past the edge, that boundary included, and no further (scx issue
    /// 3986). A wall 30 high, asked upwards from its foot.
    #[test]
    fn a_foot_is_on_the_wall_within_one_resolution_of_its_edge() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [80.0, 10.0, 30.0].map(Length::from_mm);
        let wall = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc));
        let wall = wall.unwrap().body;
        let front = wall.faces().find(|f| {
            let b = f.bounding_box().unwrap();
            b.max().y < 1.0
        });
        let front = front.unwrap();
        let Surface::Plane(plane) = front.surface() else {
            panic!("a plane");
        };
        let p = Point3::new(20.0, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let on = |over: f64| {
            let at = (p, up, 30.0 + over);
            foot_on(front, plane.frame(), at, wall.resolution()).map(|q| q.z)
        };
        for over in [-1.0, 0.0, 3.6e-15, 9.99e-6, 1e-5] {
            assert_eq!(on(over), Some(30.0 + over), "{over}");
        }
        for over in [1.001e-5, 1.0] {
            assert_eq!(on(over), None, "{over}");
        }
    }

    /// `read` stopped at each of its payments in turn ends there; how many it makes.
    fn every_stop<T>(read: impl Fn(&mut Walk<'_>) -> Result<T, InsertError>) -> u64 {
        for fuse in 0.. {
            let (stop, mut all) = (Stop::new(), Budget::unlimited());
            let mut walk = Walk::new(&mut all, &stop);
            walk.fuse = Some(fuse);
            match read(&mut walk) {
                Err(InsertError::Stopped) => {}
                Ok(_) => return fuse,
                Err(e) => panic!("{fuse}: {e:?}"),
            }
        }
        unreachable!()
    }

    /// A boss of 400 faces read under a round that takes away, among 300 other features, and under one that
    /// adds, its bore of 200 faces apart: one boss with the bore, whichever is first, each face paid for
    /// before it is read, and a stop at any payment ends it.
    #[test]
    fn a_boss_read_under_two_blends_is_one_and_its_reads_are_paid_for() {
        let id = FaceId::from_raw;
        let of = |faces: core::ops::Range<u32>, adds: Option<bool>| Feature {
            support: id(9000),
            faces: faces.map(id).collect(),
            column: adds.map(|adds| Column {
                frame: Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                segs: Vec::new(),
                footbox: Extent3d::hull([Point3::ORIGIN]).unwrap(),
                walls: vec![id(0)],
                over: None,
                slopes: None,
                alone: None,
                adds,
            }),
            through: None,
            bores: Vec::new(),
            mouths: Vec::new(),
            open: false,
            beside: None,
            leans: false,
        };
        // (faces of the boss, its bore's among them or not, and whose column it has)
        let read = |adds: bool, w: &mut Walk<'_>| {
            let mut all: Vec<_> = (0..300)
                .map(|i| of(5000 + i..5001 + i, Some(!adds)))
                .collect();
            all.push(of(0..if adds { 400 } else { 200 }, Some(!adds)));
            let mut new = of(0..if adds { 200 } else { 400 }, Some(adds));
            let bores = [of(200..400, None)];
            let bores = if adds { &bores[..] } else { &[] };
            let one = one_of_two(&mut all, &mut new, bores, w)?;
            let kept = all.pop().unwrap();
            Ok((one, kept.faces.len(), kept.column.unwrap().adds))
        };
        for adds in [true, false] {
            let mut all = Budget::unlimited();
            let got = read(adds, &mut Walk::new(&mut all, &Stop::new())).unwrap();
            assert_eq!(got, (Some(id(0)), 200, false));
            let least = if adds {
                300 + 400 + 200 + 400
            } else {
                300 + 200
            };
            assert!(alone::tests::at_every_unit(&|w| read(adds, w).map(drop)) >= least / 16);
            assert!(every_stop(|w| read(adds, w)) > 0);
        }
        // of two rounds that take away, or two that add, neither is changed
        let mut two = vec![of(0..4, Some(true))];
        let mut new = of(0..4, Some(true));
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let got = one_of_two(&mut two, &mut new, &[], &mut Walk::new(&mut free, &stop)).unwrap();
        assert!(got.is_none() && new.column.is_some());
    }

    /// The mouths of a hole along a step's wall in the side of a round boss are curved in the side's uv, and
    /// telling that they are inner loops takes thousands of enclosures. Each is paid for before it is made:
    /// a short grant and a stop end the read in the middle of them, as what they are.
    #[test]
    fn a_curved_mouth_is_paid_for_as_it_is_refined() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let at = |p: [f64; 3], z: Vec3, x: Vec3| {
            Frame::new(Point3::new(p[0], p[1], p[2]), z, x).unwrap()
        };
        let slab = at([0.0, 30.0, 20.0], Vec3::Z, Vec3::X);
        let slab = scx_make::block(&slab, [80.0, 30.0, 30.0].map(mm), &mut cx).unwrap();
        let turn = Vec3::new(fmath::cos(0.5), 0.0, fmath::sin(0.5));
        let boss = at([40.0, 38.0, 37.0], -Vec3::Y, turn);
        let boss = scx_make::cylinder(&boss, mm(8.5), mm(10.5), &mut cx).unwrap();
        let hole = at([5.0, 28.75, 37.0], Vec3::X, Vec3::Y);
        let hole = scx_make::cylinder(&hole, mm(0.75), mm(70.0), &mut cx).unwrap();
        let b = boolean(&slab.body, &boss.body, BooleanOp::Union, &mut cx).unwrap();
        let b = boolean(&b.body, &hole.body, BooleanOp::Subtract, &mut cx).unwrap();
        let body = b.body;
        let mut dear = 0;
        for f in body.faces().filter(|f| f.loops().count() > 1) {
            let one = BTreeSet::from([f.id()]);
            let read = |w: &mut Walk<'_>| inner_rims(&body, (&BTreeSet::new(), &one), w);
            let mut all = Budget::unlimited();
            assert!(
                read(&mut Walk::new(&mut all, &Stop::new()))
                    .unwrap()
                    .is_empty()
            );
            let work = all.used();
            if work < 1000 {
                continue;
            }
            dear += 1;
            for k in [0, 1, work / 2, work - 1] {
                let mut short = Budget::new(k);
                let out = read(&mut Walk::new(&mut short, &Stop::new()));
                assert!(
                    matches!(out, Err(InsertError::Exhausted(_))),
                    "{k} of {work}"
                );
            }
            let (free, mut all) = (Stop::new(), Budget::unlimited());
            let mut walk = Walk::new(&mut all, &free);
            walk.fuse = Some(u64::MAX);
            read(&mut walk).unwrap();
            let pays = u64::MAX - walk.fuse.unwrap();
            for fuse in [0, 1, pays / 2, pays - 1] {
                let (stop, mut all) = (Stop::new(), Budget::unlimited());
                let mut walk = Walk::new(&mut all, &stop);
                walk.fuse = Some(fuse);
                assert!(
                    matches!(read(&mut walk), Err(InsertError::Stopped)),
                    "{fuse}"
                );
                assert!(all.used() < work, "{fuse}");
            }
        }
        assert!(dear > 0);
    }

    /// A loop looked at as one foot of several, a post of many sides on its one foot and a bar on two: from the
    /// first of the rim's edges on, all of it is paid for before it is read. Short of it the read is spent, and
    /// stopped before it begins it charges nothing.
    #[test]
    fn a_foot_of_several_is_paid_for_from_its_first_edge() {
        use alone::tests::many_sided;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            let size = size.map(Length::from_mm);
            scx_make::block(&at, size, &mut cx).unwrap().body
        };
        let slab = block([0.0, 0.0, 0.0], [40.0, 20.0, 5.0]);
        let bar = block([5.0, 5.0, 4.0], [30.0, 10.0, 4.0]);
        let slot = block([12.0, 0.0, 5.0], [16.0, 20.0, 1.5]);
        let on = boolean(&slab, &bar, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let bridge = boolean(&on, &slot, BooleanOp::Subtract, &mut cx).unwrap();
        let bridge = bridge.body;
        let flat = bridge.faces().find(|f| f.loops().count() == 3);
        let flat = flat.unwrap().id();
        let paid = |(body, support): (&Brep, FaceId)| {
            let face = body.face(support).unwrap();
            let rims = face.loops().zip(&face.record().loops);
            let foot = rims.filter(|(_, r)| r.is_outer(face.surface()) == Some(false));
            let rim: Vec<_> = foot
                .map(|(l, _)| l.uses().map(|u| u.edge().id()).collect())
                .next()
                .unwrap();
            let asked = BTreeSet::new();
            let read = |budget: &mut Budget, stop: &Stop| {
                let mut plain = scx_brep::op::PlainCx::new();
                let mut cx = plain.cx(&doc);
                cx.stop = stop;
                on_feet(body, support, &rim, (1.0, &asked), budget, &cx)
            };
            let (free, set) = (Stop::new(), Stop::new());
            set.set();
            let mut all = Budget::unlimited();
            let (bores, mouths) = read(&mut all, &free).unwrap();
            assert!(bores.is_empty() && mouths.is_empty());
            let work = all.used();
            for k in 0..work {
                let out = read(&mut Budget::new(k), &free).map(|_| ());
                assert_eq!(out.unwrap_err().kind(), ErrorKind::Exhausted, "{k}");
            }
            assert!(read(&mut Budget::new(work), &free).is_ok());
            let mut none = Budget::unlimited();
            let out = read(&mut none, &set).map(|_| ());
            assert!(matches!(out, Err(InsertError::Stopped)));
            assert_eq!(none.used(), 0);
            work
        };
        let post = |n: u32| {
            let (body, top) = many_sided(n);
            paid((&body, top))
        };
        let (one, four) = (post(50), post(200));
        assert!(four >= 3 * one && four <= 5 * one, "{one} {four}");
        assert!(paid((&bridge, flat)) > 0);
    }

    /// What a boss's own piece lies against: 600 and 2400 round faces and as many corners are read, and as many
    /// entries of what a Boolean made against those. All is paid for before it is read, the work grows with their
    /// number, and a stop or a spent budget ends it as that. A face of another round is told as that whatever the
    /// order, one of the support's own is passed over, one of the part counts where it goes below the support,
    /// and none counts of a solid that is not kept.
    #[test]
    fn what_a_boss_s_piece_lies_against_is_paid_for_and_stopped() {
        use alone::tests::at_every_unit;
        use scx_brep::Origins;
        let doc = scx_brep::Document::default();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = scx_testkit::bodies::made::block(&at, [4.0; 3].map(Length::from_mm), &doc);
        let body = body.unwrap().body;
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let edges: Vec<_> = body.edges().collect();
        let mut plain = scx_brep::op::PlainCx::new();
        let ask = BlendAsk {
            edges: vec![edges[0].id()],
            size: Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let one = crate::blend(&body, &[ask], &mut plain.cx(&doc)).unwrap();
        let one = one.made.first().unwrap();
        let of = |n: usize| {
            let made: Vec<_> = (0..n)
                .map(|i| MadeFace {
                    face: faces[i % 6],
                    edge: edges[i % 12].id(),
                    ..one.clone()
                })
                .collect();
            let turned: Vec<_> = (0..n)
                .map(|i| {
                    let v = edges[i % 12].start().id();
                    let shape = crate::CornerShape::Mitre;
                    crate::MadeCorner::new(&body, v, shape, vec![faces[i % 6]]).unwrap()
                })
                .collect();
            (made, turned)
        };
        let mut work = Vec::new();
        for n in [600, 2400] {
            let (made, turned) = of(n);
            let stop = Stop::new();
            let asks = [BlendAsk {
                edges: (0..n).map(|i| edges[i % 12].id()).collect(),
                size: Size::Radius(Length::from_mm(1.0)),
                section: scx_surface::blend::Section::Circle,
            }];
            let near = |w: &mut Walk<'_>| Near::of(&body, &asks, (&made, &turned), |_| false, w);
            let read = at_every_unit(&|w| near(w).map(|_| ()));
            let all = near(&mut Walk::new(&mut Budget::unlimited(), &stop)).unwrap();
            assert_eq!(all.others.len(), 6);
            let rolls = Near::of(
                &body,
                &asks,
                (&made, &turned),
                |_| true,
                &mut Walk::new(&mut Budget::unlimited(), &stop),
            );
            assert!(rolls.unwrap().others.is_empty());

            let from = |f: FaceId| {
                let of = Origin::Operand(scx_brep::Operand::from_raw(1), Entity::Face(f));
                Origins::new(vec![of])
            };
            // faces of the part: none that a blend made
            let part = |i: usize| FaceId::from_raw(u32::try_from(9000 + i).unwrap());
            let mut c = Changes::default();
            c.faces.created = (0..n).map(|i| (faces[i % 6], from(part(i)))).collect();
            let at = |z: f64| (Point3::new(0.0, 0.0, z), Vec3::Z);
            let met = |c: &Changes, kept: bool, z: f64, w: &mut Walk<'_>| {
                all.met(&body, c, |_| kept, at(z), w)
            };
            // every face lies above the plane, so each is read to the end
            let sought = at_every_unit(&|w| met(&c, true, -9.0, w).map(|_| ()));
            work.push((read, sought));
            let told = |c: &Changes, kept: bool, z: f64| {
                met(c, kept, z, &mut Walk::new(&mut Budget::unlimited(), &stop)).unwrap()
            };
            assert_eq!(told(&c, true, -9.0), Met::default());
            assert!(told(&c, true, 9.0).part);
            assert_eq!(told(&c, false, 9.0), Met::default());
            let least = faces[2].min(faces[3]);
            for two in [[2, 3], [3, 2]] {
                let mut c = c.clone();
                c.faces
                    .created
                    .extend(two.map(|i: usize| (faces[0], from(faces[i]))));
                assert_eq!(told(&c, true, -9.0).other, Some(least));
                assert_eq!(told(&c, false, -9.0), Met::default());
            }
        }
        for (one, four) in [(work[0].0, work[1].0), (work[0].1, work[1].1)] {
            assert!(one >= 600 / u64::from(READ_PER_UNIT), "{one}");
            assert!(four > 2 * one && four <= 4 * one + 4, "{one} {four}");
        }
    }

    /// Where a boss's piece is not compared with the part blended by the support's own rounds alone, the refusal
    /// carries what failed and has its kind, and names the other picked edges, least first and once each, as not
    /// told; a stop stays a stop. An edge that only a made face has, as the arc a round is wrapped round, is none
    /// of them, and the asks that are left keep their places.
    #[test]
    fn a_boss_s_piece_not_compared_says_what_failed() {
        let doc = scx_brep::Document::default();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = scx_testkit::bodies::made::block(&at, [4.0; 3].map(Length::from_mm), &doc);
        let body = body.unwrap().body;
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
        let mut plain = scx_brep::op::PlainCx::new();
        let ask = BlendAsk {
            edges: vec![edges[0]],
            size: Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let one = crate::blend(&body, &[ask], &mut plain.cx(&doc)).unwrap();
        let one = one.made.first().unwrap();
        // one face is of an edge the body does not have, one of an edge that was not picked
        let none = scx_brep::EdgeId::from_raw(7000);
        assert!(body.edge(none).is_none());
        let made =
            [(0, edges[0]), (1, edges[7]), (2, none), (3, edges[5])].map(|(f, edge)| MadeFace {
                face: faces[f],
                edge,
                ..one.clone()
            });
        let pick = |of: &[usize]| BlendAsk {
            edges: of.iter().map(|&e| edges[e]).collect(),
            size: Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let asks = [pick(&[7]), pick(&[3, 0, 7])];
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut walk = Walk::new(&mut budget, &stop);
        let rolls = |e| e == edges[0];
        let near = Near::of(&body, &asks, (&made, &[]), rolls, &mut walk).unwrap();
        let (own, places) = near.own_asks(&asks, &mut walk).unwrap();
        assert_eq!((own, places), (vec![pick(&[0])], vec![1]));
        let mut others = vec![edges[3], edges[7]];
        others.sort();

        let failed = InsertError::Kept {
            face: faces[5],
            cause: KeepError::SidesDoNotClose {
                support: faces[5],
                sides: Vec::new(),
                why: None,
            },
        };
        let told = near.among(faces[5], &mut walk).unwrap();
        let told = told.not_told(failed.clone());
        assert_eq!(told.kind(), failed.kind());
        let want = KeepError::RoundsNotTold {
            support: faces[5],
            edges: others.clone(),
            why: Box::new(failed),
        };
        let face = faces[5];
        assert_eq!(told, InsertError::Kept { face, cause: want });
        let told = near.among(face, &mut walk).unwrap();
        assert_eq!(told.not_told(InsertError::Stopped), InsertError::Stopped);
        let cause = KeepError::OneOfRounds {
            support: face,
            edges: others,
        };
        let told = near.among(face, &mut walk).unwrap().taken();
        assert_eq!(told, InsertError::Kept { face, cause });
    }

    /// The rims of a boss's other holes: a slab with a block of 200 sides on it has none, the rim there being
    /// hollow; seen as a boss's, 600 edges are each looked up in the history, and one that is cut or gone
    /// refuses. All of it is paid for before it is read, and a stop or a spent budget ends it as that.
    #[test]
    fn a_boss_s_other_mouths_are_paid_for_and_stopped() {
        use alone::tests::{at_every_unit, many_sided};
        let (body, _) = many_sided(200);
        let faces: BTreeSet<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = plain.cx(&doc);
        let any = *faces.first().unwrap();
        let of = (any, &BTreeSet::new(), &faces);
        let read = |budget: &mut Budget| other_mouths(&body, of, 1.0, budget, &cx);
        let mut all = Budget::unlimited();
        assert!(read(&mut all).unwrap().is_empty());
        let work = all.used();
        assert!(work >= 200 / u64::from(READ_PER_UNIT));
        for k in 0..work {
            let out = read(&mut Budget::new(k));
            assert!(
                matches!(out, Err(InsertError::Exhausted(_) | InsertError::Plan(_))),
                "{k}"
            );
            assert_eq!(out.unwrap_err().kind(), ErrorKind::Exhausted, "{k}");
        }
        assert!(read(&mut Budget::new(work)).is_ok());

        let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
        let hole = *faces.first().unwrap();
        let holes: Vec<_> = edges.iter().map(|&e| (hole, e, hole)).collect();
        let adding = BTreeSet::from([edges[0]]);
        let named = |all: &[scx_brep::EdgeId]| {
            let mut c = Changes::default();
            for &e in all {
                let from = Origin::Operand(TAKEN_OFF, Entity::Edge(e));
                c.edges
                    .created
                    .push((e, scx_brep::Origins::new(vec![from])));
            }
            c
        };
        let named = |all: &[scx_brep::EdgeId]| {
            let mut c = named(all);
            let from = Origin::Operand(TAKEN_OFF, Entity::Face(hole));
            let from = scx_brep::Origins::new(vec![from]);
            c.faces.created.push((hole, from));
            c
        };
        let (whole, less) = (named(&edges), named(&edges[1..]));
        let ask = |c: &Changes, back: Back, w: &mut Walk<'_>| {
            mouths_open(&body, (&body, c, back), (&holes, &adding), w)
        };
        let look = |c: &Changes, w: &mut Walk<'_>| ask(c, Back::Put, w);
        let least = u64::try_from(3 * edges.len()).unwrap() / u64::from(READ_PER_UNIT);
        assert!(at_every_unit(&|w| look(&whole, w)) >= least);
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let gone = look(&less, &mut Walk::new(&mut free, &stop));
        assert!(matches!(
            gone,
            Err(InsertError::Kept { cause: KeepError::SealedCut { edge, .. }, .. }) if edge == edges[0]
        ));

        // on a boss that stays, what no list names is there as it was, what is removed or absorbed is not,
        // and a tool's entity of the same number is none of the body's
        let stays = |c: &Changes, w: &mut Walk<'_>| ask(c, Back::Stayed, w);
        let (mut long, mut merged) = (Changes::default(), Changes::default());
        long.edges.removed = (9000..12000).map(scx_brep::EdgeId::from_raw).collect();
        assert!(at_every_unit(&|w| stays(&long, w)) >= least + 3000 / u64::from(READ_PER_UNIT));
        long.edges.removed.insert(0, edges[7]);
        merged.edges.merged.push(scx_brep::Merge {
            survivor: edges[8],
            absorbed: vec![edges[9]],
            taken: Vec::new(),
        });
        let refused = |c: &Changes| {
            let got = stays(c, &mut Walk::new(&mut Budget::unlimited(), &stop));
            matches!(got, Err(InsertError::Kept { .. }))
        };
        assert!(refused(&long));
        assert!(refused(&merged));
        assert!(!refused(&whole));
    }

    /// The histories a peg's union is composed of are paid for by all they name, as often as they name it: a
    /// face the peg's own history makes of 5000, and 8 faces of the union each made of that one. So are the
    /// boxes of what is joined, the last of many faces in reach. Short of it, or stopped at any payment, each
    /// ends there.
    #[test]
    fn what_joining_a_peg_reads_is_paid_for_and_stopped() {
        use scx_brep::{Document, Origins};
        use scx_testkit::bodies::made;
        let id = FaceId::from_raw;
        let (origins, times) = (5000, 8);
        let mut own = Changes::default();
        let many = (0..origins).map(|k| Origin::Face(id(k))).collect();
        own.faces.created.push((id(40), Origins::new(many)));
        let mut step = Changes::default();
        let peg = Origin::Operand(scx_brep::Operand::from_raw(1), Entity::Face(id(40)));
        step.faces.created = (100..100 + times)
            .map(|k| (id(k), Origins::new(vec![peg])))
            .collect();

        let doc = Document::default();
        let posts = |x: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            made::block(&at, [1.0; 3].map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        let mut row = posts(0.0).into_draft();
        for k in 1..60 {
            row.append(&posts(2.0 * f64::from(k))).unwrap();
        }
        let row = row.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let last = posts(118.5);
        let near: Vec<FaceId> = last.faces().map(scx_brep::Face::id).collect();
        let reach = |walk: &mut Walk<'_>| reached_by(&last, &near[..1], &row, walk);
        let out = Kit {
            body: last.clone(),
            changes: own,
        };
        let composed = |walk: &mut Walk<'_>| {
            let to = (Changes::default(), &mut Vec::new(), &mut [][..]);
            let live = |_: Entity| Origin::Free;
            joined(to, (step.clone(), &last), (&out, &last), live, walk).map(|_| ())
        };
        let far = posts(500.0);
        let clear = |walk: &mut Walk<'_>| reached_by(&far, &near, &row, walk);

        let spent = |read: &dyn Fn(&mut Walk<'_>) -> Result<(), InsertError>, least: u64| {
            let stop = Stop::new();
            let mut all = Budget::unlimited();
            read(&mut Walk::new(&mut all, &stop)).unwrap();
            let paid = all.used();
            assert!(paid >= least, "{paid} for {least}");
            for grant in (0..16).map(|k| paid * k / 16).chain([paid - 1]) {
                let ends = read(&mut Walk::new(&mut Budget::new(grant), &stop));
                assert!(matches!(ends, Err(InsertError::Exhausted(_))), "{grant}");
            }
            assert!(read(&mut Walk::new(&mut Budget::new(paid), &stop)).is_ok());
            assert!(every_stop(read) > 1);
        };
        spent(&composed, u64::from(origins * times) / 16);
        spent(&|w| reach(w).map(|f| assert_eq!(f, Some(near[0]))), 60);
        spent(&|w| clear(w).map(|f| assert_eq!(f, None)), 60 * 6 * 6 / 16);
    }

    /// A bored boss of many sides across the mouth of a hole, read where the fill goes over that mouth ([`beside`])
    /// and where it is clear of it ([`across_clear`]): the bore is a cut of its own in both, the work grows with the
    /// boss, and a stop or any smaller grant ends the read as that.
    #[test]
    fn a_bored_boss_across_a_cut_is_paid_for_and_stopped() {
        use alone::tests::pillar;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let slab =
            scx_make::block(&at(0.0, 0.0, -4.0), [10.0, 10.0, 4.0].map(mm), &mut cx).unwrap();
        let hole = scx_make::cylinder(&at(6.5, 5.0, -5.0), mm(1.0), mm(6.0), &mut cx).unwrap();
        let bore = scx_make::cylinder(&at(4.5, 5.0, 0.5), mm(0.3), mm(3.0), &mut cx).unwrap();
        let mut of = |a: &Brep, b: &Brep, how| boolean(a, b, how, &mut cx).unwrap().body;
        let mut paid = |n: u32| {
            let holed = of(&slab.body, &hole.body, BooleanOp::Subtract);
            let on = of(&holed, &pillar(n, 0.0, 2.0), BooleanOp::Union);
            let body = of(&on, &bore.body, BooleanOp::Subtract);
            let level = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 0.0);
            let top = body
                .faces()
                .find(|f| f.loops().count() == 2 && level(f))
                .unwrap();
            let support = top.id();
            let rims = top.loops().zip(&top.record().loops);
            let mut inner = rims.filter(|(_, r)| r.is_outer(top.surface()) == Some(false));
            let rim: Vec<_> = inner
                .next()
                .unwrap()
                .0
                .uses()
                .map(|u| u.edge().id())
                .collect();
            let (mut walls, mut risers) = (BTreeSet::new(), BTreeSet::new());
            for &e in &rim {
                let fins: Vec<_> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
                let wall = *fins.iter().find(|&&f| f != support).unwrap();
                walls.insert(wall);
                let highest = body
                    .face(wall)
                    .unwrap()
                    .uses()
                    .any(|u| u.start().point().z > 1.0);
                if highest {
                    risers.insert(wall);
                }
            }
            assert!(!risers.is_empty() && risers.len() < walls.len());
            let asked = BTreeSet::new();
            let read = |over: bool, budget: &mut Budget, stop: &Stop| {
                let mut plain = scx_brep::op::PlainCx::new();
                let mut cx = plain.cx(&doc);
                cx.stop = stop;
                if over {
                    let on = (support, Mouth::Under(rim[0]), (Vec3::X, 1.0));
                    let kept = beside(&body, on, (&walls, &risers, &rim), &asked, budget, &cx)?;
                    Ok(kept.map(|k| (k.bores.len(), k.mouths.len())))
                } else {
                    let found = across_clear(&body, support, &rim, (1.0, &asked), budget, &cx)?;
                    Ok(found.map(|(bores, mouths)| (bores.len(), mouths.len())))
                }
            };
            [true, false].map(|over| {
                let (free, set) = (Stop::new(), Stop::new());
                set.set();
                let mut all = Budget::unlimited();
                assert_eq!(read(over, &mut all, &free).unwrap(), Some((1, 0)), "{over}");
                let work = all.used();
                for k in 0..work {
                    let out: Result<_, InsertError> = read(over, &mut Budget::new(k), &free);
                    assert_eq!(out.unwrap_err().kind(), ErrorKind::Exhausted, "{over} {k}");
                }
                assert!(read(over, &mut Budget::new(work), &free).is_ok());
                let out = read(over, &mut Budget::unlimited(), &set);
                assert!(matches!(out, Err(InsertError::Stopped)), "{over}");
                work
            })
        };
        let (one, four) = (paid(40), paid(160));
        for (one, four) in one.into_iter().zip(four) {
            assert!(four > one + 120 / u64::from(READ_PER_UNIT), "{one} {four}");
        }
    }

    /// What is read for a cut with a boss across its mouth, on parts of 200 sides of which it takes one face or
    /// two: each read ends at any unit it pays for, on a stop there and on a grant that ends there.
    #[test]
    fn the_reads_of_a_boss_across_a_cut_are_paid_for_and_stopped() {
        use alone::tests::{at_every_unit, many_sided, pillar};
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut block = |[x, y, z]: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), &mut cx)
                .unwrap()
                .body
        };
        let slab = block([0.0, 0.0, -4.0], [10.0, 10.0, 4.0]);
        let tabs = [(0.5, None), (0.9, None), (1.0, Some(2)), (2.0, Some(2))]
            .map(|(tab, ends)| (block([4.5, 1.0, -1.0], [1.0, 8.0, 1.0 + tab]), tab, ends));
        let mut of = |a: &Brep, b: &Brep, how| boolean(a, b, how, &mut cx).unwrap();
        let free = |read: &dyn Fn(&mut Walk<'_>)| {
            read(&mut Walk::new(&mut Budget::unlimited(), &Stop::new()));
        };
        let near = |b: &Brep, f: FaceId| {
            let off = |p: Point3| (p.x - 5.0).abs() < 2.0 && (p.y - 5.0).abs() < 2.0;
            b.face(f).unwrap().uses().all(|u| off(u.start().point()))
        };
        let around = |b: &Brep| -> Vec<FaceId> {
            let all = b.faces().map(scx_brep::Face::id);
            all.filter(|&f| near(b, f)).collect()
        };
        // the void of a hole of 200 sides: its two mouths
        let holed = of(&slab, &pillar(200, -5.0, 6.0), BooleanOp::Subtract).body;
        let walls = around(&holed);
        assert_eq!(walls.len(), 200);
        let void = of(&slab, &holed, BooleanOp::Subtract);
        let read = |w: &mut Walk<'_>| mouths(&void.body, &void.changes, &walls, w);
        free(&|w| assert_eq!(read(w).unwrap().len(), 2));
        assert!(at_every_unit(&|w| read(w).map(drop)) >= 3 * 200 / 16);
        // its history: a stop or a spent budget in it is no other refusal
        let carry = |w: &mut Walk<'_>| {
            let of = (Changes::default(), &mut Vec::new(), &mut [][..]);
            let step = (void.changes.clone(), &void.body);
            carried_over(of, step, |_, _| Ok(vec![Origin::Free]), w).map(drop)
        };
        assert!(at_every_unit(&carry) >= 3 * 200 / 16);

        // a post of 200 sides alone
        let (posted, top) = many_sided(200);
        let sides = around(&posted);
        assert_eq!(sides.len(), 201);
        let post = of(&posted, &slab, BooleanOp::Subtract);
        let read = |w: &mut Walk<'_>| solids_of(&post.body, &sides, &post.changes, w);
        free(&|w| assert_eq!(read(w).unwrap().len(), 1));
        assert!(at_every_unit(&|w| read(w).map(drop)) >= 2 * 200 / 16);
        // over one of its sides stands its lid, and none of the other sides and faces
        let (one, none) = (BTreeSet::from([sides[0]]), BTreeSet::new());
        let read =
            |w: &mut Walk<'_>| stands_over(&posted, top, [Vec3::X, Vec3::Z], (&one, &none), w);
        free(&|w| {
            let found = read(w).unwrap().unwrap().found;
            assert!(matches!(found[..], [(low, true)] if (low - 3.0).abs() < 1e-9));
        });
        assert!(at_every_unit(&|w| read(w).map(drop)) >= 5 * 200 / 16);
        // its foot, 200 straight edges, far off the band
        let band = Band::Slabs {
            at: Point3::new(0.0, 100.0, 0.0),
            x: Vec3::X,
            slabs: vec![(Vec3::X, [0.0, 10.0]), (Vec3::Y, [0.0, 1.0])],
            across: Across::Whole,
        };
        let edge = posted.edges().next().unwrap().id();
        let read = |w: &mut Walk<'_>| mouth(&posted, (top, 1), &none, (edge, &band), w);
        free(&|w| assert_eq!(read(w).unwrap(), Mouth::Clear));
        assert!(at_every_unit(&|w| read(w).map(drop)) >= 200);
        let read = |w: &mut Walk<'_>| height_of(&posted, &sides, (Point3::ORIGIN, Vec3::Z), w);
        free(&|w| assert!((read(w).unwrap().unwrap() - 3.0).abs() < 1e-9));
        assert!(at_every_unit(&|w| read(w).map(drop)) >= 1000);

        // the run of 200 sides past the hole's mouth, 1 high, about a tab: with one it goes over it has no end
        let run = pillar(200, 0.0, 1.0);
        for (block, tab, ends) in tabs {
            let part = of(&slab, &block, BooleanOp::Union);
            let low = of(&run, &part.body, BooleanOp::Subtract);
            let read = |w: &mut Walk<'_>| {
                ends_beside(
                    (&low.body, &low.changes),
                    (Point3::ORIGIN, Vec3::Z),
                    1.0,
                    &none,
                    w,
                )
            };
            free(&|w| assert_eq!(read(w).unwrap().map(|e| e.len()), ends, "tab {tab}"));
            if ends.is_some() {
                assert!(at_every_unit(&|w| read(w).map(drop)) >= 200 / 16);
            }
        }
    }
}
