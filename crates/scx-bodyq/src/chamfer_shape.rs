// Written for solidcorex. Apache-2.0.
//! [`chamfer_shape`]: whether a face has the shape of a chamfer, read from the body as it stands
//! (row `PF13486`, rulings D214 and D216). Who made the face, and how, is not asked.
//!
//! **The shape.** One strip between two faces that would meet in a sharp edge if carried on. In sections
//! square to that virtual edge the strip's setback on each of the two is positive and the same all
//! along the run, its section is straight, and both setbacks are small beside their faces. The two setbacks need not
//! be equal (1 x 2), and each stays with its own face. A short flat that was drawn on purpose has that shape too,
//! and is then a chamfer: on a hexagonal section with one side much shorter than its neighbours, that side.
//!
//! **How it is read.**
//! 1. Faces split without need are joined first ([`faces_on_one_surface`]): the pieces of the strip, and
//!    those of each face beside it. Two pieces beside the strip that share no edge are one face too where
//!    they lie on one surface.
//! 2. Every two faces beside the strip are a candidate pair. At places along the edge each shares with
//!    the strip, the point of the virtual edge is found whose section holds that place, on the two surfaces
//!    carried on ([`Work::corner`]). Its distance is the setback there. At the strip's ends the distances
//!    run from nothing to the strip's length, so an end is no side of it. A hole or a slot only
//!    takes away places. Where one place finds no such point, the two are no pair.
//! 3. The pair must be the only one.
//! 4. Each setback is compared with the full width of its face, counted along the section between its
//!    virtual edges: the setback, the face to where it first ends, and there the setback of a strip or a round
//!    that takes off its far edge ([`Work::cut_back`]), a strip's up to [`NARROW`] of the whole and a round's up
//!    to [`WIDE`]. So a cut on the far edge changes nothing. Up to
//!    [`NARROW`] of it the strip is a chamfer, up to [`WIDE`] it is unclear, above it is none. That is asked on
//!    every section, and the greater part of the run decides: a hole or a slot across less than half of it does
//!    not count, one that runs all along does. Where the parts are so near to half each that the places
//!    read could turn the answer, [`DENSE`] places are read, and if that settles nothing it is unclear.
//! 5. Where one of the two faces is itself cut off a corner together with the strip, the two are side by
//!    side ([`Unclear::SideBySide`]), whichever of them is asked. So they are where that face is a chamfer by
//!    1 to 4 too, with the strip as one of its faces, and the strip is not the narrower of the two. So on a regular
//!    hexagonal or octagonal bar every face is unclear. On a square bar 10 wide with its four edges cut by `c` the
//!    shape alone decides which faces are the chamfers, the narrower ones: to `c = 2.929` the cuts,
//!    above that the lands left between them, `10 - 2 c` wide. There, and to `c = 3.333`, a cut is a chamfer
//!    where it is the only one and unclear where all four edges are cut.
//!
//! Analytic faces and their spline copies are read alike: a net that is proved to be an analytic surface
//! is read as that one ([`FaceSurface::recognized`](crate::FaceSurface::recognized)), any other is carried
//! on by its own continuation, and a procedural surface is read on its net.
//! An edge written as a spline is read at a limited number of its parameters. Where nearly all of its length lies in a sliver
//! of them (a straight edge with end weights 1 and 1e16) a hole or a slot there can be missed, and the answer can
//! differ from the plain edge's.
//!
//! **Constant** is a setback whose least and greatest reading differ by at most 1 in 1000 of it, or by at most
//! the body's resolution where that is more. Nothing else widens that. A place is known as well as its edge lies on the
//! two faces it parts, and a width that ends at an edge is known as well as that edge. Where that leaves the answer open,
//! or a place could not be read at all, a strip that is narrow enough is [`Unclear::Uncertain`] and no chamfer.
//!
//! **A round or a strip** is told by the angle at which it meets its face, at every place read along that edge: smooth up to
//! a sine of 1 in 1000. The edge may be written a little off the two, so the angle where they do meet is held within what
//! the greatest curvatures of the two allow. Where that leaves both open, both limits are asked, and the strip beside is
//! [`Unclear::Uncertain`] if that matters. A round let into its face crosses it beyond the place where their normals agree.
//! While the angle there is smooth it is a round, and ends where the normals agree.
//!
//! **What is proved, and what is read.** This tells what somebody meant, and proves nothing about the body. Everything is
//! read at a limited number of places: on each edge 16 or more, and seven across the strip. Where the two faces beside the strip are planes,
//! cylinders, cones, spheres or tori that one translation or one turn carries into themselves, every piece of them, bounds say
//! that a chamfer's setbacks, its straight section and the greater part of its widths hold between the places too. Then
//! [`ChamferShape::sampled`] is false. For any other pair, and where no bound is found, the places alone decide, and it is true:
//! a bulge, a swing of an edge or a slot that lies wholly between two places is missed there, however high it is. How far
//! the edges lie off their faces, that there is no second pair, and that a face is no chamfer are always read.
//!
//! The work is a unit for every edge, knot, place and foot read, paid before it is read or in blocks on the way. It
//! grows with the edges of the faces beside the strip, and with the square of the number of those faces.
//! [`ChamferShapes`] reads each thing once for all faces that are asked.

mod between;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::patch::Jet;
use scx_surface::{Surface, extend_by_margin};

use crate::error::BodyqError;
use crate::face_surface::face_surface;
use crate::geom::ABOVE;
use crate::one_surface::{face_covers, faces_on_one_surface};
use between::{Motion, stray};

/// A strip is a chamfer where each setback is at most this part of its face's full width (ruling D216), within
/// [`SAME`] of it.
pub const NARROW: f64 = 1.0 / 3.0;
/// Above this part, within [`SAME`] of it, it is none.
pub const WIDE: f64 = 0.5;
/// Two faces run smoothly into each other where the sine of the angle between their normals is at most this.
const SMOOTH: f64 = 1e-3;
/// Places read along a run where fewer could turn the answer.
const DENSE: usize = 2048;
/// Places read where an edge lies between two of fewer, and could end the face there.
const FINER: usize = 256;
/// A strip's section may bow by this part of its width and still be straight.
const BOW: f64 = 1e-3;
/// Two setbacks along the run are the same within this part of them ([`SAME_SIZE`](crate::SAME_SIZE), as
/// a radius is), or within the body's resolution where that is more. A chamfer that runs on past the end of a
/// face it was made on, into the next one's, leaves the exact setback by some 5e-5 there.
const SAME: f64 = crate::SAME_SIZE;
/// A reading's error below this part of the resolution is taken for none: rounding, and the last step to the
/// virtual edge.
const EXACT: f64 = 1e-3;
/// Where across the strip its section is read, as parts of the way between its edges. Unevenly, so that a
/// section that swings about the straight line does not meet it at all of them.
const ACROSS: [f64; 7] = [0.11, 0.26, 0.43, 0.5, 0.62, 0.79, 0.93];
/// The sine of the angle from which on two straight edges run across each other.
const ACROSS_EACH_OTHER: f64 = 0.05;
/// Where two faces meet at an angle whose sine is at most this, a bend of one of them matters for where they meet,
/// however little they lie apart.
const SHALLOW: f64 = 0.05;
/// How far from a tangent edge it is read how fast the faces turn away from each other, in resolutions.
const AWAY: f64 = 10.0;
/// The halvings that find where a plane cuts an edge between two of its points.
const CUT_HALVINGS: usize = 40;
/// Points, knots or places read between two payments.
const BLOCK: usize = 64;
/// Passes that halve the long pieces of an edge.
const HALVINGS: usize = 40;
/// Steps to the virtual edge. Planes take one, and the steps converge quadratically.
const STEPS: usize = 24;
/// Places read inside a straight edge; four times as many on any other, and on each span of a spline at
/// least two.
const PLACES: usize = 16;
/// The chord from a strip's edge to where its face ends runs along the face where the face is no
/// farther from the chord's middle than this part of it. Across a bore it is half.
const ALONG: f64 = 0.3;

/// A face beside a chamfer.
#[derive(Debug, Clone, PartialEq)]
pub struct ChamferSide {
    /// Its pieces on one surface, the first one beside the strip.
    pub faces: Vec<FaceId>,
    /// How far the strip's edge on it stands from the virtual sharp edge.
    pub setback: Length,
    /// Its full width, between its virtual edges (module docs, 4): the median over the run.
    pub width: Length,
    /// The surface it was read on: the analytic one a net is proved to be, within the body's resolution.
    pub surface: Surface,
}

/// One section of a strip, square to its virtual edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChamferSection {
    /// Where the strip meets each of its two sides, in their order.
    pub rails: [Point3; 2],
    /// The point of the virtual edge.
    pub corner: Point3,
    /// The unit direction of the virtual edge there.
    pub along: Vec3,
}

/// A strip and the two faces it runs between.
#[derive(Debug, Clone, PartialEq)]
pub struct ChamferShape {
    /// The pieces of the strip, the asked one first.
    pub strip: Vec<FaceId>,
    /// The two faces, the one with the smaller face id first.
    pub sides: [ChamferSide; 2],
    /// The strip's width across the run.
    pub width: Length,
    /// A section near the middle of the run.
    pub section: ChamferSection,
    /// Whether it was read and not proved (module docs): what lies between the places read is then not known.
    pub sampled: bool,
}

/// Why a strip that could be a chamfer is not read as one.
#[derive(Debug, Clone, PartialEq)]
pub enum Unclear {
    /// More than one pair of faces beside it would do.
    Pairs,
    /// It and this face beside it cut off one corner together. Where both faces beside it do, either may be
    /// named.
    SideBySide(FaceId),
    /// Its setback on this face is between [`NARROW`] and [`WIDE`] of the face's full width, or too near to
    /// either to tell.
    Wide(FaceId),
    /// It is narrow, but its edges lie too far off its faces, or could not be read everywhere, to tell whether
    /// its setbacks are constant.
    Uncertain,
}

/// What a face is, by its shape ([`chamfer_shape`]).
#[derive(Debug, Clone, PartialEq)]
pub enum StripShape {
    /// A chamfer.
    Chamfer(Box<ChamferShape>),
    /// It could be one, and why it is not taken for one.
    Unclear {
        /// The reason.
        why: Unclear,
        /// The two faces it would run between, each with its pieces; more than one such pair with
        /// [`Unclear::Pairs`] alone.
        between: Vec<[Vec<FaceId>; 2]>,
    },
    /// Not a chamfer, by what was read.
    Other,
}

/// A curve edge, and points along it dense enough to bracket where a plane cuts it. No piece between two of
/// them is much longer than the others, whatever the curve's parameter does.
struct Run<'b> {
    curve: &'b Curve,
    points: Vec<(f64, Point3)>,
    /// How far along the edge each point is.
    lengths: Vec<f64>,
    /// How far the curve may leave the chord from each point to the next.
    strays: Vec<f64>,
    /// The circle it is proved to run along, and within what.
    arc: Option<(Circle, f64)>,
}

/// A [`Run`] and the face behind it, or beside the strip.
#[derive(Clone)]
struct Rim<'b> {
    edge: EdgeId,
    face: FaceId,
    run: Arc<Run<'b>>,
}

/// A place on an edge between the strip and a face beside it.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    edge: EdgeId,
    /// Its parameter, and those of the places before and after it on the edge.
    t: f64,
    span: [f64; 2],
    /// The places before and after it.
    from: Point3,
    to: Point3,
    /// How far the edge may leave the chord between those two, and how much longer than it the edge can be.
    stray: f64,
    longer: f64,
    /// How far the edge may lie from it in the section, as far as those two.
    wander: f64,
    /// The unit direction into the face, square to the edge.
    into: Vec3,
    /// The length of edge it stands for; 0 at an edge's ends.
    weight: f64,
    /// How far along the face it may lie from where the strip meets it: what the edge lies off the two, over
    /// the sine of the angle between them. Twice that where the angle is small ([`SHALLOW`]): a round that is met short
    /// of its end or beyond it is off by half the sine times the way.
    off: f64,
    /// The same for the end of a round. Where the two run smoothly into each other, how far one lies off the other says next
    /// to nothing of where that is, and their normals do ([`Work::contact`]).
    drawn: f64,
    /// Whether the two may run smoothly into each other where they meet, and whether they may not ([`Work::place`]).
    smooth: [bool; 2],
}

/// An edge between the strip and a face beside it.
#[derive(Clone)]
struct Rail<'b> {
    rim: Rim<'b>,
    places: Arc<[Place]>,
    /// Whether every place on it was read.
    whole: bool,
}

/// The surface a face is read on.
#[derive(Clone)]
struct Read {
    surface: Surface,
    over: Extent2d,
    /// How far the face may lie from it.
    off: f64,
}

impl Read {
    /// Whether what was told of the section on this face holds on `other` too: the same surface, read over as much of it where
    /// it is a net, and no nearer to its face.
    fn says_for(&self, other: &Self) -> bool {
        let (a, b) = (&self.over, &other.over);
        self.off >= other.off
            && (!matches!(self.surface, Surface::Nurbs(_))
                || (a.x_min() <= b.x_min()
                    && a.y_min() <= b.y_min()
                    && a.x_max() >= b.x_max()
                    && a.y_max() >= b.y_max()))
            && self.surface == other.surface
    }

    /// Whether a point whose foot on the surface is at `uv` is one beside this face, and not beside another piece of the strip:
    /// a net may end at the face's own edge, or go on as another piece.
    fn is_beside(&self, uv: Point2) -> bool {
        let o = &self.over;
        !matches!(self.surface, Surface::Nurbs(_))
            || (o.x_min() < uv.x && uv.x < o.x_max() && o.y_min() < uv.y && uv.y < o.y_max())
    }
}

/// What a pair's places say of one setback.
struct Setback {
    back: f64,
    /// The least and the greatest it can be, by [`Place::drawn`].
    range: [f64; 2],
    /// Where the virtual edge can lie, as setbacks from the places read: the least and the greatest.
    corner: [f64; 2],
    sections: Vec<Section>,
    /// The point of the virtual edge in each of the sections.
    corners: Vec<Point3>,
    /// Whether it is constant for all that its places leave open, and every one of them was read.
    sure: bool,
    /// By how much it may change.
    spread: f64,
    /// Whether that holds between the places too.
    proved: bool,
}

/// A full width, and the weight of the place it was read at.
type Width = (f64, f64);

/// The widths, and the least and the greatest they can be.
type Widths = (Vec<Width>, [Vec<Width>; 2]);

/// A place, the normal of the section through it, and the setback there.
type Section = (Place, Vec3, f64);

/// What lies behind the edges of a face that is being measured, as far as it is read: what has cut the face back there,
/// and how far along the face each of those edges may lie from where it is written.
struct Beyond {
    cuts: BTreeMap<FaceId, Cut>,
    edges: BTreeMap<EdgeId, f64>,
}

/// A face beside the strip, its pieces joined.
struct Side<'b> {
    /// The least id of its faces: the name that no order of reading changes.
    name: FaceId,
    faces: Vec<FaceId>,
    read: Read,
    rails: Vec<Rim<'b>>,
    places: Vec<Place>,
    /// Whether every place on its rails was read.
    whole: bool,
}

/// Where a pair's sections lie, and what they read.
struct Fit {
    setbacks: [f64; 2],
    /// The least and the greatest each of them can be.
    ranges: [[f64; 2]; 2],
    /// [`Setback::corner`] of each.
    corners: [[f64; 2]; 2],
    width: f64,
    section: ChamferSection,
    /// For each side, a section for each of its places with a weight.
    sections: [Vec<Section>; 2],
    /// The two surfaces carried on.
    on: [Read; 2],
    /// What carries the two into themselves ([`Work::motion`]), if with it the setbacks are bounded between the places. Each
    /// is read on the first of its pieces that was met: [`Work::all_carried`] says it of the rest.
    way: Option<(Motion, f64)>,
    /// By how much the setbacks may change.
    spread: f64,
    /// Whether both setbacks are [`Setback::sure`], and every place was read.
    sure: bool,
}

/// A setback beside its face's full width.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Room {
    Narrow,
    Unclear,
    Wide,
}

/// What lies behind a far edge of a face: how far it has cut the face back, and whether it is a round.
#[derive(Clone, Copy)]
struct Cut {
    back: f64,
    /// The least and the greatest it can be.
    range: [f64; 2],
    /// [`Setback::corner`] of it.
    corner: [f64; 2],
    /// Whether it may be a round, and whether it may be none.
    smooth: [bool; 2],
    /// Whether every place on its edges was read.
    whole: bool,
    /// Whether its setback is [`Setback::sure`].
    sure: bool,
    /// Whether what its places say holds between them too.
    proved: bool,
}

impl Cut {
    const NONE: Self = Self {
        back: 0.0,
        range: [0.0; 2],
        corner: [0.0; 2],
        smooth: [false, true],
        whole: true,
        sure: true,
        proved: true,
    };

    /// The full width of a face that is `bare` wide without it. A round counts to it up to [`WIDE`]. A strip does
    /// where it could be a chamfer itself: any more is a face of its own, as the side of a square bar is behind a
    /// cut edge.
    fn full(self, bare: f64) -> f64 {
        let full = bare + self.back;
        if self.back <= self.most()[1] * full {
            full
        } else {
            bare
        }
    }

    /// The part of the full width up to which it counts: the least and the greatest that can be, as it may be a strip or
    /// a round.
    fn most(self) -> [f64; 2] {
        let [round, strip] = self.smooth;
        [
            if strip { NARROW } else { WIDE },
            if round { WIDE } else { NARROW },
        ]
        .map(|x| x * (1.0 + SAME))
    }

    /// The least and the greatest that [`Cut::full`] can be, where the edge between the two may lie `lies` from where it
    /// is written. Wherever it lies, the strip gains what the face loses, and the distance between the virtual edges
    /// stays. So where the strip counts, the width is as sure as the virtual edge, and where it doesn't, only as sure as
    /// the edge. It may count and may not where the limit lies between the least and the greatest its setback can be,
    /// and where that may not be constant. A round's is, and a round is one by how it runs into its faces. Where that
    /// can't be told, both limits are asked.
    fn can_be(self, bare: f64, lies: f64) -> [f64; 2] {
        let without = [bare - lies, bare + lies];
        if self.back <= 0.0 {
            return without;
        }
        let with = self.corner.map(|back| bare + back);
        let [least, most] = self.most();
        let counts = self.range[0] <= most * with[1];
        let not = self.range[1] > least * with[0] || (self.smooth[1] && !self.sure);
        match (counts, not) {
            (true, false) => with,
            (false, _) => without,
            (true, true) => [with[0].min(without[0]), with[1].max(without[1])],
        }
    }
}

/// A face's full width, and the room a setback has on it.
#[derive(Clone, Copy)]
struct Span {
    width: f64,
    /// The least and the greatest part of it that the setback can take.
    share: [f64; 2],
    room: Room,
    /// Whether every setback that its readings allow gives this answer.
    told: bool,
}

impl Span {
    /// Whether the setback takes no more than [`NARROW`], or may not.
    fn may_be_narrow(&self) -> bool {
        self.room == Room::Narrow || !self.told
    }
}

/// What has been read of a body, each thing once.
#[derive(Default)]
struct Known<'a> {
    joined: BTreeMap<FaceId, Arc<[FaceId]>>,
    surfaces: BTreeMap<FaceId, Read>,
    runs: BTreeMap<EdgeId, Option<Arc<Run<'a>>>>,
    /// By the edge and the face beside the strip.
    rails: BTreeMap<(EdgeId, FaceId), Option<Rail<'a>>>,
    /// By the faces asked: a face is asked with other pieces of it or without.
    beside: BTreeMap<Vec<FaceId>, Arc<[Side<'a>]>>,
    /// By the name of the face that is cut back, and the face behind its edge.
    cuts: BTreeMap<(FaceId, FaceId), Cut>,
}

struct Work<'a, 'w> {
    body: &'a Brep,
    approx: f64,
    known: &'w mut Known<'a>,
    /// Cleared where a width rests on something that could not be read.
    sure: bool,
    /// Cleared where a width is not bounded between the places.
    proved: bool,
    budget: &'w mut Budget,
    stop: &'w Stop,
}

/// [`chamfer_shape`] for several faces of one body: what one answer reads of the body the next one does not pay
/// for again. The answers are the same.
pub struct ChamferShapes<'a> {
    body: &'a Brep,
    known: Known<'a>,
}

impl<'a> ChamferShapes<'a> {
    /// Nothing is read yet.
    #[must_use]
    pub fn new(body: &'a Brep) -> Self {
        Self {
            body,
            known: Known::default(),
        }
    }

    /// As [`chamfer_shape`].
    ///
    /// # Errors
    ///
    /// As [`chamfer_shape`]. What was read until then is kept.
    pub fn shape(
        &mut self,
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<StripShape, BodyqError> {
        let mut w = Work {
            body: self.body,
            approx: self.body.resolution().approx().mm(),
            known: &mut self.known,
            sure: true,
            proved: true,
            budget,
            stop,
        };
        w.shape(face)
    }
}

/// Whether face `face` of `body` has the shape of a chamfer (module docs), and between which faces.
///
/// Each setback is measured against its own face's full width, between that face's virtual edges. Up to
/// [`NARROW`] of it is a chamfer, up to [`WIDE`] is unclear, more is none. What cuts off the face's far edge is
/// added back to the full width, a strip where it is at most [`NARROW`] of that width and a round where it
/// is at most [`WIDE`] (ruling of 01-01 on D216); anything larger is a face of its own, and the width ends at it.
///
/// # Errors
///
/// Refused for a face the body does not have; [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`].
pub fn chamfer_shape(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<StripShape, BodyqError> {
    ChamferShapes::new(body).shape(face, budget, stop)
}

/// The pieces of two faces, the one with the smaller name first.
fn between(a: &Side<'_>, b: &Side<'_>) -> [Vec<FaceId>; 2] {
    let (a, b) = if b.name < a.name { (b, a) } else { (a, b) };
    [a.faces.clone(), b.faces.clone()]
}

/// Whether the strip with the shares `a` is narrower than the one with `b`, whatever their readings leave open: by its
/// greater share, and where those are the same by the other. A share is the least and the greatest it can be.
fn narrower(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> bool {
    let order = |[x, y]: [[f64; 2]; 2]| {
        [
            [x[0].max(y[0]), x[1].max(y[1])],
            [x[0].min(y[0]), x[1].min(y[1])],
        ]
    };
    let less = |x: f64, y: f64| y - x > SAME * y;
    for (x, y) in order(a).into_iter().zip(order(b)) {
        if less(x[1], y[0]) {
            return true;
        }
        if less(y[0], x[1]) {
            return false;
        }
    }
    false
}

/// Whether `setback` is within the part `limit` of the full width on the greater part of the run; `None` where
/// the places read, as far apart as they are, could say either.
fn within_part(widths: &[(f64, f64)], setback: f64, limit: f64) -> Option<bool> {
    let fits = |w: f64| setback <= limit * (1.0 + SAME) * w;
    let all: f64 = widths.iter().map(|x| x.1).sum();
    let good: f64 = widths.iter().filter(|x| fits(x.0)).map(|x| x.1).sum();
    let most = widths.iter().map(|x| x.1).fold(0.0, f64::max);
    let next = widths.iter().skip(1).chain(widths.first());
    let turns = widths
        .iter()
        .zip(next)
        .filter(|(x, y)| fits(x.0) != fits(y.0))
        .count();
    // each turn lies somewhere between two places
    let doubt = if turns == 0 {
        0.0
    } else {
        (turns + 1) as f64 * most
    };
    ((good - 0.5 * all).abs() > doubt || turns == 0).then_some(good >= 0.5 * all)
}

/// As [`room`] where each width holds for all of the run about its place, the least or the greatest it can be there:
/// nothing lies between two of them. `doubt` is how far the run's length isn't known.
fn room_there(widths: &[(f64, f64)], setback: f64, doubt: f64) -> Option<Room> {
    let all: f64 = widths.iter().map(|x| x.1).sum();
    let part = |limit: f64| {
        let fits = |w: f64| setback <= limit * (1.0 + SAME) * w;
        let good: f64 = widths.iter().filter(|x| fits(x.0)).map(|x| x.1).sum();
        ((good - 0.5 * all).abs() > doubt).then_some(good > 0.5 * all)
    };
    match (part(NARROW), part(WIDE)) {
        (Some(true), _) => Some(Room::Narrow),
        (Some(false), Some(true)) => Some(Room::Unclear),
        (_, Some(false)) => Some(Room::Wide),
        _ => None,
    }
}

fn room(widths: &[(f64, f64)], setback: f64) -> Option<Room> {
    match (
        within_part(widths, setback, NARROW),
        within_part(widths, setback, WIDE),
    ) {
        (Some(true), _) => Some(Room::Narrow),
        (Some(false), Some(true)) => Some(Room::Unclear),
        (_, Some(false)) => Some(Room::Wide),
        _ => None,
    }
}

/// Whether the edges of the two with the strip run across each other, by more than [`ACROSS_EACH_OTHER`]. Two faces
/// meet in an edge that both of a strip's run along, so these are no pair: over a run of `l` one of the setbacks
/// changes by `0.025 l` at least, which is more than 1 in 1000 of it unless it is 25 times the run. The many edges
/// of a large outline are told apart so. A run so short that the edges' own errors, each some `zone`, could turn them
/// by as much is read like any other.
fn crossing(a: &Side<'_>, b: &Side<'_>, zone: f64) -> bool {
    let way = |s: &Side<'_>| {
        let run = &s.rails.first()?.run;
        let ([(_, p), (_, q)], Curve::Line(_)) = (run.points.as_slice(), run.curve) else {
            return None;
        };
        let (length, unit) = (*q - *p).length_and_unit()?;
        Some((length, unit.as_vec()))
    };
    let (Some((l, a)), Some((m, b))) = (way(a), way(b)) else {
        return false;
    };
    let sin = a.cross(b).length();
    sin > ACROSS_EACH_OTHER && sin * l.min(m) > 100.0 * zone
}

impl<'a> Work<'a, '_> {
    fn shape(&mut self, face: FaceId) -> Result<StripShape, BodyqError> {
        let asked = self.joined(face)?;
        // read in one order, whichever piece is asked
        self.pay(asked.len())?;
        let mut strip = asked.clone();
        strip.sort_unstable();
        let sides = self.beside(&strip)?;
        let mut fits: Vec<(usize, usize, Fit, [Point3; 2])> = Vec::new();
        for (i, a) in sides.iter().enumerate() {
            self.pay(sides.len() - i)?;
            for (j, b) in sides.iter().enumerate().skip(i + 1) {
                if crossing(a, b, self.zone()) {
                    continue;
                }
                if let Some(fit) = self.corner(a, b)?
                    && let Some(ends) = self.straight(&strip, a, b, &fit)?
                {
                    fits.push((i, j, fit, ends));
                }
            }
        }
        let mut read = Vec::new();
        for (i, j, fit, ends) in fits {
            let (Some(a), Some(b)) = (sides.get(i), sides.get(j)) else {
                continue;
            };
            let spans = self.spans(a, b, &fit, &strip)?;
            // what lies between the places is asked of a strip alone: on a large face it would cost the most and say the least
            let mut proved = false;
            if spans.iter().all(Span::may_be_narrow) {
                let within = self.bow(fit.width) - fit.spread;
                match self.straight_all_along(&strip, ends, fit.way, within)? {
                    Some(false) => continue,
                    told => proved = told.is_some(),
                }
            }
            read.push((a, b, fit, proved, spans));
        }
        if read.len() > 1 {
            let close = read
                .iter()
                .any(|(.., spans)| spans.iter().all(|x| x.room < Room::Wide || !x.told));
            return Ok(if close {
                StripShape::Unclear {
                    why: Unclear::Pairs,
                    between: read.iter().map(|(a, b, ..)| between(a, b)).collect(),
                }
            } else {
                StripShape::Other
            });
        }
        let Some((a, b, fit, proved, spans)) = read.pop() else {
            return Ok(StripShape::Other);
        };
        let way = fit.way.filter(|_| proved && self.proved);
        let unclear = |why| StripShape::Unclear {
            why,
            between: vec![between(a, b)],
        };
        let shares = spans.each_ref().map(|x| x.share);
        let room = spans[0].room.max(spans[1].room);
        // a side that takes too much leaves no doubt, whatever the other one does
        let wide = spans.each_ref().map(|x| x.told && x.room == Room::Wide);
        for (near, far, wide) in [(a, b, wide[1]), (b, a, wide[0])] {
            // what takes too much of a face does so too as a part of a larger corner on it
            if !wide && self.side_by_side(&strip, (room, shares, fit.width), near, far)? {
                return Ok(unclear(Unclear::SideBySide(near.name)));
            }
        }
        if wide == [false; 2] && spans.iter().any(|x| !x.told) {
            return Ok(unclear(Unclear::Uncertain));
        }
        match room {
            Room::Narrow if !(fit.sure && self.sure) => return Ok(unclear(Unclear::Uncertain)),
            Room::Narrow => {}
            Room::Unclear => {
                let on = if fit.setbacks[0] * spans[1].width >= fit.setbacks[1] * spans[0].width {
                    a
                } else {
                    b
                };
                return Ok(unclear(Unclear::Wide(on.name)));
            }
            Room::Wide => return Ok(StripShape::Other),
        }
        let sampled = match way {
            Some((way, _)) => !self.all_carried(way, &[a, b])?,
            None => true,
        };
        let side = |s: &Side<'a>, k: usize| ChamferSide {
            faces: s.faces.clone(),
            setback: Length::from_mm(fit.setbacks.get(k).copied().unwrap_or(0.0)),
            width: Length::from_mm(spans.get(k).map_or(0.0, |x| x.width)),
            surface: s.read.surface.clone(),
        };
        let mut sides = [side(a, 0), side(b, 1)];
        let mut section = fit.section;
        if b.name < a.name {
            sides.reverse();
            section.rails.reverse();
        }
        Ok(StripShape::Chamfer(Box::new(ChamferShape {
            strip: asked,
            sides,
            width: Length::from_mm(fit.width),
            section,
            sampled,
        })))
    }

    fn pay(&mut self, units: usize) -> Result<(), BodyqError> {
        self.stop.check()?;
        Ok(self.budget.charge(units as u64)?)
    }

    /// `face` and the faces it is split from.
    fn joined(&mut self, face: FaceId) -> Result<Vec<FaceId>, BodyqError> {
        self.pay(1)?;
        if let Some(known) = self.known.joined.get(&face).cloned() {
            self.pay(known.len())?;
            return Ok(known.to_vec());
        }
        let all = faces_on_one_surface(self.body, &[face], &[], self.budget, self.stop)?.faces;
        self.known.joined.insert(face, all.as_slice().into());
        Ok(all)
    }

    /// The edges of the faces `of` that lead out of them: the edge, and the face behind it.
    fn outline(&mut self, of: &[FaceId]) -> Result<Vec<(EdgeId, FaceId, FaceId)>, BodyqError> {
        let all: BTreeSet<FaceId> = of.iter().copied().collect();
        let mut out = Vec::new();
        for &f in of {
            let Some(face) = self.body.face(f) else {
                continue;
            };
            for u in face.uses() {
                self.pay(1)?;
                let mut fins = u.edge().fins();
                if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) {
                    let other = if a.face == f { b.face } else { a.face };
                    if !all.contains(&other) {
                        out.push((u.edge().id(), f, other));
                    }
                }
            }
        }
        Ok(out)
    }

    /// The faces beside `strip`, each joined with its pieces.
    fn beside(&mut self, strip: &[FaceId]) -> Result<Arc<[Side<'a>]>, BodyqError> {
        self.pay(1)?;
        if let Some(known) = self.known.beside.get(strip) {
            return Ok(Arc::clone(known));
        }
        let sides: Arc<[Side<'a>]> = self.beside_read(strip)?.into();
        self.known.beside.insert(strip.to_vec(), Arc::clone(&sides));
        Ok(sides)
    }

    fn beside_read(&mut self, strip: &[FaceId]) -> Result<Vec<Side<'a>>, BodyqError> {
        let mut sides: Vec<Side<'a>> = Vec::new();
        let mut known: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (edge, from, other) in self.outline(strip)? {
            let Some(rail) = self.rail(edge, [from, other], 0)? else {
                continue;
            };
            let Rail {
                rim: rail,
                places,
                whole,
            } = rail;
            let mut at = known.get(&other).copied();
            if at.is_none() {
                for (i, s) in sides.iter().enumerate() {
                    if self.same(s, other, &rail)? {
                        at = Some(i);
                        break;
                    }
                }
                // a piece of a face already met that shares no edge with it
                if let Some(i) = at
                    && let Some(s) = sides.get_mut(i)
                {
                    let more = self.joined(other)?;
                    known.extend(more.iter().map(|&f| (f, i)));
                    s.name = more.iter().copied().fold(s.name, FaceId::min);
                    s.faces.extend(more);
                }
            }
            if let Some(s) = at.and_then(|i| sides.get_mut(i)) {
                s.rails.push(rail);
                s.places.extend_from_slice(&places);
                s.whole &= whole;
                continue;
            }
            let read = self.surface(other)?;
            let faces = self.joined(other)?;
            known.extend(faces.iter().map(|&f| (f, sides.len())));
            sides.push(Side {
                name: faces.iter().copied().fold(other, FaceId::min),
                faces,
                read,
                rails: vec![rail],
                places: places.to_vec(),
                whole,
            });
        }
        Ok(sides)
    }

    /// Whether `other`, met along `rail`, lies on the surface of `side`.
    fn same(&mut self, side: &Side<'a>, other: FaceId, rail: &Rim<'_>) -> Result<bool, BodyqError> {
        for &(_, p) in &rail.run.points {
            let Some((q, _)) = self.foot(&side.read.surface, None, p)? else {
                return Ok(false);
            };
            // the edge may lie off its own face by as much again; what follows decides
            if q.distance(p) > 2.0 * self.approx {
                return Ok(false);
            }
        }
        let Some(&one) = side.faces.first() else {
            return Ok(false);
        };
        let (Some(a), Some(b)) = (self.body.face(one), self.body.face(other)) else {
            return Ok(false);
        };
        if a.surface() == b.surface() {
            return Ok(true);
        }
        let onto = |w: &mut Self, f, s| face_covers(w.body, f, s, w.approx, w.budget, w.stop);
        Ok(onto(self, other, a.surface())?.is_ok() && onto(self, one, b.surface())?.is_ok())
    }

    /// The surface `face` is read on: the analytic one it is proved to be, else its own.
    fn surface(&mut self, face: FaceId) -> Result<Read, BodyqError> {
        self.pay(1)?;
        if let Some(known) = self.known.surfaces.get(&face) {
            return Ok(known.clone());
        }
        let on = face_surface(self.body, face)?;
        let own = on.surface();
        let mut read = Read {
            surface: drawn(own),
            over: on.domain(),
            off: 0.0,
        };
        if matches!(own, Surface::Nurbs(_) | Surface::Procedural(_)) {
            let within = Accuracy::new(Length::from_mm(self.approx));
            if let Some(within) = within
                && let Some(found) = on.recognized(within, self.budget, self.stop)?
            {
                read.surface = found.surface;
                read.off = found.deviation.mm();
            }
        }
        self.known.surfaces.insert(face, read.clone());
        Ok(read)
    }

    /// Into how many pieces the knots cut a curve: those inside the interval are walked, and paid for.
    fn pieces(&mut self, curve: &Curve, interval: &Extent1d) -> Result<usize, BodyqError> {
        let Curve::Nurbs(n) = curve else {
            return Ok(if matches!(curve, Curve::Line(_)) {
                1
            } else {
                PLACES
            });
        };
        let knots = n.knots();
        let from = knots.partition_point(|k| *k <= interval.min());
        let to = knots.partition_point(|k| *k < interval.max()).max(from);
        let (mut spans, mut last) = (1, interval.min());
        for block in knots.get(from..to).unwrap_or_default().chunks(BLOCK) {
            self.pay(block.len())?;
            for &k in block {
                spans += usize::from(k > last);
                last = k;
            }
        }
        Ok((4 * spans).max(PLACES))
    }

    /// The points of a curve at `at`, paid for block by block.
    fn points(&mut self, curve: &Curve, at: &[f64]) -> Result<Vec<(f64, Point3)>, BodyqError> {
        let mut out = Vec::new();
        for block in at.chunks(BLOCK) {
            self.pay(block.len())?;
            out.extend(block.iter().map(|&t| (t, curve.point(t))));
        }
        Ok(out)
    }

    /// The edge as a [`Run`]; `None` for one collapsed to a point.
    fn run(&mut self, edge: EdgeId) -> Result<Option<Arc<Run<'a>>>, BodyqError> {
        self.pay(1)?;
        if let Some(known) = self.known.runs.get(&edge) {
            return Ok(known.clone());
        }
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(edge).map(scx_brep::Edge::shape)
        else {
            self.known.runs.insert(edge, None);
            return Ok(None);
        };
        let n = self.pieces(curve, interval)?;
        let mut points = Vec::new();
        for from in (0..=n).step_by(BLOCK) {
            let at: Vec<f64> = (from..(from + BLOCK).min(n + 1))
                .map(|k| within(interval, k as f64 / n as f64))
                .collect();
            points.extend(self.points(curve, &at)?);
        }
        // a rational curve may run through most of its length in little of its parameter
        let halvings = if n == 1 { 0 } else { HALVINGS };
        for _ in 0..halvings {
            self.pay(points.len())?;
            let long = 2.0 * chords(&points).sum::<f64>() / n as f64;
            let halves: Vec<f64> = points
                .windows(2)
                .zip(chords(&points))
                .filter_map(|(p, d)| match p {
                    [(a, _), (b, _)] if d > long => Some(0.5 * (a + b)),
                    _ => None,
                })
                .collect();
            if halves.is_empty() {
                break;
            }
            points.extend(self.points(curve, &halves)?);
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        let mut lengths = vec![0.0];
        let mut sum = 0.0;
        for d in chords(&points) {
            sum += d;
            lengths.push(sum);
        }
        let units = enclosure_units(curve) as usize;
        let mut strays = Vec::new();
        for pair in points.windows(2) {
            self.pay(units)?;
            if let &[(s, p), (t, q)] = pair {
                strays.push(stray(curve, [s, t], [p, q])[0]);
            }
        }
        let arc = match curve {
            Curve::Circle(c) => Some((*c, 0.0)),
            Curve::Nurbs(c) if c.degree() == 2 && c.weights().is_some() => {
                self.pay(units * points.len())?;
                curve
                    .as_arc_within(*interval, self.approx)
                    .map(|(c, _, off)| (c, off))
            }
            _ => None,
        };
        let run = Arc::new(Run {
            curve,
            points,
            lengths,
            strays,
            arc,
        });
        self.known.runs.insert(edge, Some(Arc::clone(&run)));
        Ok(Some(run))
    }

    fn rim(&mut self, edge: EdgeId, face: FaceId) -> Result<Option<Rim<'a>>, BodyqError> {
        let run = self.run(edge)?;
        Ok(run.map(|run| Rim { edge, face, run }))
    }

    /// An edge between the strip's face `strip` and `face`, with the places read on it: `least` or more.
    fn rail(
        &mut self,
        edge: EdgeId,
        [strip, face]: [FaceId; 2],
        least: usize,
    ) -> Result<Option<Rail<'a>>, BodyqError> {
        self.pay(1)?;
        if least == 0
            && let Some(known) = self.known.rails.get(&(edge, face))
        {
            return Ok(known.clone());
        }
        let rail = self.rail_read(edge, [strip, face], least)?;
        if least == 0 {
            self.known.rails.insert((edge, face), rail.clone());
        }
        Ok(rail)
    }

    fn rail_read(
        &mut self,
        edge: EdgeId,
        [strip, face]: [FaceId; 2],
        least: usize,
    ) -> Result<Option<Rail<'a>>, BodyqError> {
        let Some(rim) = self.rim(edge, face)? else {
            return Ok(None);
        };
        let (Some(e), Some(f), Some(from)) = (
            self.body.edge(edge),
            self.body.face(face),
            self.body.face(strip),
        ) else {
            return Ok(None);
        };
        let Some(fin) = e.fins().find(|n| n.face == face) else {
            return Ok(None);
        };
        let (own, other) = (drawn(f.surface()), drawn(from.surface()));
        let run = Arc::clone(&rim.run);
        let inner = match run.curve {
            Curve::Line(_) => PLACES.max(least),
            _ => (4 * PLACES).max(least).max(run.points.len() / 2),
        };
        let mut places = Vec::new();
        let mut whole = true;
        let (mut near, mut next) = (None, None);
        let mut carried = None;
        for (t, weight) in self.cells(&run, inner)? {
            let jet = run.curve.jet::<1>(t, Approach::Above);
            let feet = (
                self.foot(&own, near, jet.point)?,
                self.foot(&other, next, jet.point)?,
            );
            let (Some((p, uv)), Some((q, st))) = feet else {
                whole = false;
                continue;
            };
            (near, next) = (Some(uv), Some(st));
            let along = if fin.sense == Sense::Forward {
                jet.d[0]
            } else {
                -jet.d[0]
            };
            let (Some(n), Some(m)) = (own.normal(uv, ABOVE), other.normal(st, ABOVE)) else {
                whole = false;
                continue;
            };
            let Some((_, into)) = n.as_vec().cross(along).length_and_unit() else {
                whole = false;
                continue;
            };
            if carried.is_none() && n.as_vec().cross(m.as_vec()).length() <= SHALLOW {
                carried = Some(self.carried_by(face, 2.0 * AWAY * self.zone())?);
            }
            let place = self.place(
                [(&own, p, uv), (&other, q, st)],
                carried.as_ref().unwrap_or(&own),
                (jet.point, into.as_vec()),
                (edge, t, weight),
            )?;
            places.push(place);
        }
        let units = enclosure_units(run.curve) as usize;
        let near: Vec<(f64, Point3)> = places.iter().map(|p: &Place| (p.t, p.at)).collect();
        for (k, place) in places.iter_mut().enumerate() {
            self.pay(units)?;
            let (s, from) = near
                .get(k.saturating_sub(1))
                .copied()
                .unwrap_or((place.t, place.at));
            let (t, to) = near.get(k + 1).copied().unwrap_or((place.t, place.at));
            let [stray, longer] = stray(run.curve, [s, t], [from, to]);
            *place = Place {
                span: [s, t],
                from,
                to,
                stray,
                longer,
                ..*place
            };
        }
        Ok(Some(Rail {
            rim,
            places: places.into(),
            whole,
        }))
    }

    /// The place `at` on the edge between a face and the strip or round beside it, whose feet on the two are `feet`, and
    /// what it says of where the two meet. `carried` is the face's surface past the edge.
    ///
    /// Over the face the other one stands at a height whose slope is the sine of the angle between the two, and the slope
    /// changes by at most the sum `k` of their greatest curvatures on a unit of way. So its square changes by at most
    /// `2 k h` while the height changes by `h`, as that of a speed does. The feet lie `h` apart, and where the two meet the
    /// height is 0: the square of the sine there is within `2 k h` of the one read. Twice that is allowed for the angles that
    /// are not small. If it can lie on both sides of [`SMOOTH`], the two may run smoothly into each other, or not.
    fn place(
        &mut self,
        feet: [(&Surface, Point3, Point2); 2],
        carried: &Surface,
        (at, into): (Point3, Vec3),
        (edge, t, weight): (EdgeId, f64, f64),
    ) -> Result<Place, BodyqError> {
        let [(own, p, uv), (other, q, st)] = feet;
        let sin = match (own.normal(uv, ABOVE), other.normal(st, ABOVE)) {
            (Some(n), Some(m)) => n.as_vec().cross(m.as_vec()).length(),
            _ => 0.0,
        };
        let lies = p.distance(at) + q.distance(at);
        let height = p.distance(q);
        let level = sin <= SMOOTH;
        // the way to where they meet, and how fast they turn away from each other there
        let (way, rate) = if level {
            self.contact(carried, other, at, into)?
        } else {
            (2.0 * height / sin, 0.0)
        };
        let swing = if height <= 64.0 * f64::EPSILON * (1.0 + at.to_vec().length()) {
            0.0
        } else {
            let reach = way + lies + if level { AWAY * self.zone() } else { 0.0 };
            let bend = self.bend(own, (p, uv), reach)? + self.bend(other, (q, st), reach)?;
            // two planes: no height matters
            if bend > 0.0 { 4.0 * bend * height } else { 0.0 }
        };
        let square = sin * sin;
        let smooth = [
            square - swing <= SMOOTH * SMOOTH,
            square + swing > SMOOTH * SMOOTH,
        ];
        // `h = sin x - k x^2 / 2` at the most
        let least = if sin <= SHALLOW {
            0.0
        } else {
            (1.0 - swing / square).max(0.0).sqrt()
        };
        let off = 2.0 / (1.0 + least) * lies / sin;
        let drawn = match (level, smooth) {
            (true, [_, false]) => lies + way,
            // they may cross beyond where their normals agree
            (true, _) => lies + way + (2.0 * height / rate).sqrt(),
            (false, [true, _]) => {
                let (way, _) = self.contact(carried, other, at, into)?;
                off.max(lies + way)
            }
            (false, _) => off,
        };
        Ok(Place {
            at,
            edge,
            t,
            span: [0.0; 2],
            from: at,
            to: at,
            stray: f64::INFINITY,
            longer: f64::INFINITY,
            wander: f64::INFINITY,
            into,
            weight,
            off,
            drawn,
            smooth,
        })
    }

    /// The greatest curvature of `s` within `reach` of its point `p` at `uv`, or more; infinite where none is known. A net's is
    /// bounded by the hulls of its partials there, as far as it goes.
    fn bend(
        &mut self,
        s: &Surface,
        (p, uv): (Point3, Point2),
        reach: f64,
    ) -> Result<f64, BodyqError> {
        let bend = match s {
            Surface::Plane(_) => 0.0,
            Surface::Cylinder(c) => 1.0 / c.radius().mm(),
            Surface::Sphere(c) => 1.0 / c.radius().mm(),
            Surface::Cone(c) => {
                let (from, z) = (p - c.frame().origin(), *c.frame().z());
                let rho = (from - z * from.dot(z)).length() - reach;
                if rho > 0.0 { 1.0 / rho } else { f64::INFINITY }
            }
            Surface::Torus(t) => {
                let (major, minor) = (t.major().mm(), t.minor().mm());
                if minor < major {
                    (1.0 / minor).max(1.0 / (major - minor))
                } else {
                    f64::INFINITY
                }
            }
            Surface::Nurbs(net) => {
                let jet = s.jet::<1>(uv, ABOVE);
                let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
                    return Ok(f64::INFINITY);
                };
                // the two may stand aslant, and then a step along both goes less far than each
                let aslant = su.cross(sv).length() / (su.length() * sv.length());
                let steps = [su, sv].map(|d| 2.0 * reach / (d.length() * aslant));
                let [du, dv] = steps;
                let all = net.domain();
                let over = Extent2d::from_bounds(
                    (uv.x - du).max(all.x_min()),
                    (uv.y - dv).max(all.y_min()),
                    (uv.x + du).min(all.x_max()),
                    (uv.y + dv).min(all.y_max()),
                );
                let Some(over) = over else {
                    return Ok(f64::INFINITY);
                };
                let Some(parts) = s.jet_parts(over, BLOCK) else {
                    return Ok(f64::INFINITY);
                };
                self.pay(BLOCK * parts)?;
                s.jets_over(over).map_or(f64::INFINITY, |jets| {
                    // every way out of the box is as long as the reach, or the bound says nothing of what lies there
                    if jets.iter().any(|j| !goes_far(j, steps, reach)) {
                        return f64::INFINITY;
                    }
                    jets.iter().map(steepest).fold(0.0, f64::max)
                })
            }
            _ => f64::INFINITY,
        };
        Ok(if bend.is_nan() { f64::INFINITY } else { bend })
    }

    fn zone(&self) -> f64 {
        self.body.resolution().zone().mm()
    }

    /// The surface of `face`, carried on by `margin` where it is a net.
    fn carried_by(&mut self, face: FaceId, margin: f64) -> Result<Surface, BodyqError> {
        let read = self.surface(face)?;
        let Surface::Nurbs(net) = &read.surface else {
            return Ok(read.surface);
        };
        // as in [`Work::carried`]
        self.pay(8 * net.points().points().len())?;
        Ok(extend_by_margin(&read.surface, read.over, margin).0)
    }

    /// How far along `own` the place `p` may lie from where the round `other` ends on it: there their normals agree. `into`
    /// leads from `p` away from the round. What their normals differ by at `p` is held against how fast that
    /// grows along the round. It grows with the way where the curvatures differ. Then it is read again a tenth farther than
    /// that says: if it has turned round there, the end lies between, and if not it is unknown. Where the curvatures agree
    /// too it grows with a power of the way, and twice what that says is taken. Infinite where it doesn't grow, as then
    /// nothing says where the round ends. Then the growth itself, on a unit of way.
    fn contact(
        &mut self,
        own: &Surface,
        other: &Surface,
        p: Point3,
        into: Vec3,
    ) -> Result<(f64, f64), BodyqError> {
        const UNKNOWN: (f64, f64) = (f64::INFINITY, 0.0);
        let away = AWAY * self.zone();
        let mut apart = [Vec3::ZERO; 3];
        for (apart, part) in apart.iter_mut().zip([0.0, 0.5, 1.0]) {
            let Some(d) = self.apart(own, other, p - into * (part * away))? else {
                return Ok(UNKNOWN);
            };
            *apart = d;
        }
        let [at, near, far] = apart;
        let (here, half, whole) = (at.length(), (near - at).length(), (far - at).length());
        // rounding
        if whole <= 1e-12 {
            return Ok(UNKNOWN);
        }
        let rate = whole / away;
        if whole <= 2.5 * half {
            // the slope at `p` itself, from the two
            let slope = (near - at) * 4.0 - (far - at);
            let way = 1.1 * away * here / slope.length();
            if way <= EXACT * self.approx {
                return Ok((way, rate));
            }
            let back = if at.dot(slope) > 0.0 { way } else { -way };
            let turned = self
                .apart(own, other, p + into * back)?
                .is_some_and(|d| d.dot(at) <= 1e-6 * here * here);
            return Ok(if turned { (way, rate) } else { UNKNOWN });
        }
        // the edge's own shift adds a part that grows with the way: at most twice as far
        let q = here / whole;
        let root = if whole <= 5.0 * half {
            q.sqrt()
        } else {
            q.sqrt().sqrt()
        };
        Ok((2.0 * away * q.max(root), rate))
    }

    /// What the normals of the two differ by at the feet of `x`, whichever sides they look to.
    fn apart(
        &mut self,
        own: &Surface,
        other: &Surface,
        x: Point3,
    ) -> Result<Option<Vec3>, BodyqError> {
        let (Some((_, uv)), Some((_, st))) = (self.foot(own, None, x)?, self.foot(other, None, x)?)
        else {
            return Ok(None);
        };
        let (Some(n), Some(m)) = (own.normal(uv, ABOVE), other.normal(st, ABOVE)) else {
            return Ok(None);
        };
        let (n, m) = (n.as_vec(), m.as_vec());
        Ok(Some(if n.dot(m) < 0.0 { n + m } else { n - m }))
    }

    /// Places along `run`: its two ends with no weight, and one in each of `inner` pieces of about the
    /// same length, with that length. The parameter of a rational curve says nothing of it.
    fn cells(&mut self, run: &Run<'_>, inner: usize) -> Result<Vec<(f64, f64)>, BodyqError> {
        let (Some(&(t0, _)), Some(&(t1, _)), Some(&length)) =
            (run.points.first(), run.points.last(), run.lengths.last())
        else {
            return Ok(Vec::new());
        };
        self.pay(inner)?;
        let mut out = vec![(t0, 0.0)];
        if matches!(run.curve, Curve::Line(_)) {
            let at = |k: usize| t0 + (t1 - t0) * ((k as f64 + 0.5) / inner as f64);
            out.extend((0..inner).map(|k| (at(k), length / inner as f64)));
            out.push((t1, 0.0));
            return Ok(out);
        }
        let mut ends = vec![t0];
        let mut i = 0;
        for k in 1..inner {
            let want = length * (k as f64 / inner as f64);
            while run.lengths.get(i + 1).is_some_and(|l| *l < want) {
                i += 1;
                if i.is_multiple_of(BLOCK) {
                    self.pay(BLOCK)?;
                }
            }
            if let (Some([a, b]), Some([(s, _), (t, _)])) =
                (run.lengths.get(i..i + 2), run.points.get(i..i + 2))
                && b > a
            {
                ends.push(s + (t - s) * ((want - a) / (b - a)).clamp(0.0, 1.0));
            }
        }
        ends.push(t1);
        let both: Vec<f64> = ends
            .windows(2)
            .flat_map(|e| match e {
                [a, b] => vec![*a, 0.5 * (a + b)],
                _ => Vec::new(),
            })
            .chain(core::iter::once(t1))
            .collect();
        let both = self.points(run.curve, &both)?;
        for cell in both.windows(3).step_by(2) {
            if let [(_, a), (t, m), (_, b)] = cell {
                out.push((*t, a.distance(*m) + m.distance(*b)));
            }
        }
        out.push((t1, 0.0));
        Ok(out)
    }

    /// The point of `s` nearest `p` and its uv, carried on past a face where `s` is.
    fn foot(
        &mut self,
        s: &Surface,
        near: Option<Point2>,
        p: Point3,
    ) -> Result<Option<(Point3, Point2)>, BodyqError> {
        self.pay(1)?;
        match s.invert(p, near, None, self.budget, self.stop) {
            Ok(i) => {
                let foot = i.into_foot();
                Ok(Some((foot.point, foot.at)))
            }
            Err(scx_surface::SurfaceError::Exhausted(e)) => Err(e.into()),
            Err(scx_surface::SurfaceError::Stopped) => Err(BodyqError::Cancelled),
            // no foot is found there: no corner is read from it
            Err(_) => Ok(None),
        }
    }

    /// The point where `a` and `b` meet whose section, square to both, holds `p`; the section's
    /// normal there; and the sine of the angle the two meet at.
    fn meet(
        &mut self,
        a: &Surface,
        b: &Surface,
        p: Point3,
    ) -> Result<Option<(Point3, Vec3, f64)>, BodyqError> {
        let (mut at, mut near) = (p, [None, None]);
        let scale = 1.0 + p.to_vec().length();
        for _ in 0..STEPS {
            let (Some((qa, ua)), Some((qb, ub))) =
                (self.foot(a, near[0], at)?, self.foot(b, near[1], at)?)
            else {
                return Ok(None);
            };
            near = [Some(ua), Some(ub)];
            let (Some(na), Some(nb)) = (a.normal(ua, ABOVE), b.normal(ub, ABOVE)) else {
                return Ok(None);
            };
            let (na, nb) = (na.as_vec(), nb.as_vec());
            let Some((sin, along)) = na.cross(nb).length_and_unit() else {
                return Ok(None);
            };
            // the point p + x na + y nb on both tangent planes
            let (c, da, db) = (na.dot(nb), na.dot(qa - p), nb.dot(qb - p));
            let det = sin * sin;
            let next = p + na * ((da - c * db) / det) + nb * ((db - c * da) / det);
            let moved = next.distance(at);
            if !moved.is_finite() {
                return Ok(None);
            }
            at = next;
            if moved <= 1e-13 * scale + 1e-4 * self.approx {
                // a net that ends short of the corner has its foot on its end
                let short = qa.distance(at).max(qb.distance(at)) > self.approx;
                return Ok((!short).then_some((at, along.as_vec(), sin)));
            }
        }
        Ok(None)
    }

    /// `a` and `b` as the two sides of a strip (module docs, 2): `None` where they meet in no sharp edge, or a
    /// setback is not positive and constant.
    fn corner(&mut self, a: &Side<'a>, b: &Side<'a>) -> Result<Option<Fit>, BodyqError> {
        let (on_a, on_b) = (self.carried(a, b)?, self.carried(b, a)?);
        let rims: Vec<Rim<'a>> = a.rails.iter().chain(&b.rails).cloned().collect();
        let way = self.motion([&on_a.surface, &on_b.surface], &rims)?;
        let Some(first) = self.setback(&a.places, [&on_a, &on_b], way, &a.rails)? else {
            return Ok(None);
        };
        let Some(second) = self.setback(&b.places, [&on_b, &on_a], way, &b.rails)? else {
            return Ok(None);
        };
        let mut widths = Vec::new();
        let mut met = Vec::new();
        for (&(place, along, _), &corner) in first.sections.iter().zip(&first.corners) {
            if let Some(q) = self.nearest(b, place.at, along)? {
                widths.push((place.at.distance(q), place.weight));
                met.push(ChamferSection {
                    rails: [place.at, q],
                    corner,
                    along,
                });
            }
        }
        // no section meets both edges: they do not run beside each other
        let (Some(width), Some(&section)) = (median(widths), met.get(met.len() / 2)) else {
            return Ok(None);
        };
        Ok(Some(Fit {
            setbacks: [first.back, second.back],
            ranges: [first.range, second.range],
            corners: [first.corner, second.corner],
            width,
            section,
            sure: first.sure && second.sure && a.whole && b.whole,
            way: way.filter(|_| first.proved && second.proved),
            sections: [first.sections, second.sections],
            on: [on_a, on_b],
            spread: first.spread.max(second.spread),
        }))
    }

    /// The surface of `a`, carried on far enough to meet `b`'s where it is a net.
    fn carried(&mut self, a: &Side<'a>, b: &Side<'a>) -> Result<Read, BodyqError> {
        let Surface::Nurbs(net) = &a.read.surface else {
            return Ok(a.read.clone());
        };
        let Some(from) = a.places.iter().find(|p| p.weight > 0.0) else {
            return Ok(a.read.clone());
        };
        let points = || b.rails.iter().flat_map(|r| &r.run.points);
        self.pay(points().count())?;
        let gap = points()
            .map(|(_, q)| q.distance(from.at))
            .fold(f64::INFINITY, f64::min);
        // the continuation writes the net's points again, at most twice for each of the four sides
        self.pay(8 * net.points().points().len())?;
        let mut read = a.read.clone();
        if gap.is_finite() {
            read.surface = extend_by_margin(&a.read.surface, a.read.over, 4.0 * gap).0;
        }
        Ok(read)
    }

    /// The one setback of `places` on `own` from where it meets `other`, and the sections. `None` where there is
    /// none, or it is known not to be constant: its least and its greatest differ by more than [`SAME`] of it
    /// and by more than the resolution. That alone decides. What a place's own error leaves open is not
    /// [`Setback::sure`].
    fn setback(
        &mut self,
        places: &[Place],
        [own, other]: [&Read; 2],
        way: Option<(Motion, f64)>,
        rails: &[Rim<'a>],
    ) -> Result<Option<Setback>, BodyqError> {
        // the least and the greatest a setback can be, and those it must reach
        let (mut low, mut high) = (f64::INFINITY, 0.0_f64);
        let (mut reached, mut least) = (0.0_f64, f64::INFINITY);
        let mut range = [f64::INFINITY, 0.0];
        let mut virtual_edge = [f64::INFINITY, 0.0];
        let approx = self.approx;
        let resolution = self.zone();
        let same = |d: f64| (SAME * d).max(resolution);
        let mut sure = true;
        let mut proved = way.is_some();
        let (mut sections, mut all) = (Vec::new(), Vec::new());
        let mut before: Option<Met> = None;
        let mut corners = Vec::new();
        for &place in places {
            let Some((v, along, sin)) = self.meet(&own.surface, &other.surface, place.at)? else {
                // two faces that meet in an edge do so all along the strip; and on a net every miss is dear
                return Ok(None);
            };
            let back = place.at - v;
            let d = back.length();
            // a surface off by so much at its face is off by at most twice that a setback further on
            let corner = 2.0 * (own.off + other.off) / sin;
            let drawn = place.drawn + corner;
            range = [range[0].min(d - drawn), range[1].max(d + drawn)];
            virtual_edge = [
                virtual_edge[0].min(d - corner),
                virtual_edge[1].max(d + corner),
            ];
            let off = place.off + corner;
            let off = if off <= EXACT * approx { 0.0 } else { off };
            if d <= off {
                sure = false;
            } else if back.dot(place.into) <= 0.5 * d {
                // the face lies on the far side of its edge from the corner
                return Ok(None);
            }
            (low, high) = (low.min(d - off), high.max(d + off));
            (reached, least) = (reached.max(d - off), least.min(d + off));
            if reached - least > same(least) {
                return Ok(None);
            }
            // what lies between this place and the one before it
            let met = Met {
                edge: place.edge,
                at: place.at,
                v,
                t: place.t,
                d,
                off,
                drawn,
            };
            let mut wander = 0.0;
            if let Some(last) = before
                .replace(met)
                .filter(|m| m.edge == place.edge && m.t < place.t)
                && let Some((way, loose)) = way
                && let Some(rail) = rails.iter().find(|r| r.edge == place.edge)
            {
                self.pay(rails.len())?;
                let ends = [last.at, place.at];
                let over = [last.t, place.t];
                let between = if let Motion::Along(t) = way {
                    let normal = place.into.cross(t);
                    let on = self.carried_along(&rail.run, way, (over, ends), (last.v, normal))?;
                    on.map(|[near, far, height, goes]| {
                        wander = goes;
                        let more = 2.0 * (height + loose) / sin;
                        [near - more, far + more]
                    })
                } else {
                    let bow = self.wander(&rail.run, way, over, ends)?;
                    let [from, to] = ends.map(|p| way.flat(p) - way.flat(last.v));
                    let more = bow * (1.0 + 2.0 / sin) + 2.0 * loose / sin;
                    wander = (from - to).length() + bow;
                    let near = off_segment(Vec3::ZERO, from, to) - more;
                    Some([near, last.d.max(d) + more])
                };
                // no bound: what the places say is all there is
                let Some([near, far]) = between.filter(|x| x[1].is_finite()) else {
                    proved = false;
                    sections.extend((place.weight > 0.0).then_some((place, along, d)));
                    corners.extend((place.weight > 0.0).then_some(v));
                    all.extend((place.weight > 0.0).then_some((d, place.weight)));
                    continue;
                };
                let (off, drawn) = (off.max(last.off), drawn.max(last.drawn));
                (low, high) = (low.min(near - off), high.max(far + off));
                range = [range[0].min(near - drawn), range[1].max(far + drawn)];
                let bare = far - last.d.max(d);
                virtual_edge = [virtual_edge[0].min(near - corner), virtual_edge[1] + bare];
                if let Some((p, ..)) = sections
                    .last_mut()
                    .filter(|(p, ..): &&mut Section| p.t == last.t && p.edge == place.edge)
                {
                    p.wander = p.wander.max(wander);
                }
            }
            if place.weight > 0.0 {
                sections.push((Place { wander, ..place }, along, d));
                corners.push(v);
                all.push((d, place.weight));
            }
        }
        sure = sure && high - low <= same(low);
        Ok(median(all).map(|back| Setback {
            back,
            range: range.map(|d| d.max(0.0)),
            corner: virtual_edge.map(|d| d.max(0.0)),
            sections,
            corners,
            sure,
            spread: high - low,
            proved,
        }))
    }

    /// How far the section of a strip that is `width` wide may leave the straight line.
    fn bow(&self, width: f64) -> f64 {
        (BOW * width).max(2.0 * self.approx)
    }

    /// Whether the strip's section is a straight line, by what is read: the line between its two edges is on it at the
    /// places [`ACROSS`], and on a plane one place says it. Every piece is asked, as one may be read as a plane and the
    /// next one on the same net bulge. Then the two ends of one such line, else `None`.
    fn straight(
        &mut self,
        faces: &[FaceId],
        a: &Side<'a>,
        b: &Side<'a>,
        fit: &Fit,
    ) -> Result<Option<[Point3; 2]>, BodyqError> {
        let within = self.bow(fit.width);
        let mut ends = None;
        let mut pieces: Vec<Read> = Vec::new();
        for &face in faces {
            self.pay(1 + pieces.len())?;
            let read = self.surface(face)?;
            if !pieces.iter().any(|p| p.says_for(&read)) {
                pieces.push(read);
            }
        }
        let plane = |p: &Read| matches!(p.surface, Surface::Plane(_));
        let across: &[f64] = if pieces.iter().all(plane) {
            &[0.5]
        } else {
            &ACROSS
        };
        for (to, sections) in [(b, &fit.sections[0]), (a, &fit.sections[1])] {
            for &(place, along, _) in sections {
                let Some(q) = self.nearest(to, place.at, along)? else {
                    continue;
                };
                ends = ends.or(Some([place.at, q]));
                for part in across {
                    let mid = place.at + (q - place.at) * *part;
                    let mut near = false;
                    for piece in &pieces {
                        let Some((on, uv)) = self.foot(&piece.surface, None, mid)? else {
                            return Ok(None);
                        };
                        if on.distance(mid) <= within {
                            near = true;
                        } else if piece.is_beside(uv) {
                            return Ok(None);
                        }
                    }
                    if !near {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(ends)
    }

    /// The full widths of a pair's faces beside `strip`, and the room its setbacks have there.
    fn spans(
        &mut self,
        a: &Side<'a>,
        b: &Side<'a>,
        fit: &Fit,
        strip: &[FaceId],
    ) -> Result<[Span; 2], BodyqError> {
        let [da, db] = fit.setbacks;
        let [on_a, on_b] = &fit.on;
        Ok([
            self.span(
                a,
                (da, fit.ranges[0], fit.corners[0], &fit.sections[0]),
                ([on_a, on_b], fit.way),
                strip,
            )?,
            self.span(
                b,
                (db, fit.ranges[1], fit.corners[1], &fit.sections[1]),
                ([on_b, on_a], fit.way),
                strip,
            )?,
        ])
    }

    /// The full width of `side` beside `strip` (module docs, 4). `on` is its surface carried on, and the
    /// other face's.
    fn span(
        &mut self,
        side: &Side<'a>,
        (setback, mut ends, corner, sections): (f64, [f64; 2], [f64; 2], &[Section]),
        (on, way): ([&Read; 2], Option<(Motion, f64)>),
        strip: &[FaceId],
    ) -> Result<Span, BodyqError> {
        let mut rims = Vec::new();
        for (edge, _, behind) in self.outline(&side.faces)? {
            rims.extend(self.rim(edge, behind)?);
        }
        // a strip that ends the face on its far side too, as across a rod, is this one
        let this = Cut {
            back: setback,
            range: ends,
            corner,
            smooth: [false, true],
            whole: true,
            sure: true,
            proved: true,
        };
        let mut beyond = Beyond {
            cuts: strip.iter().map(|&f| (f, this)).collect(),
            edges: BTreeMap::new(),
        };
        let (mut widths, mut others) = self.widths(side, &rims, sections, &mut beyond)?;
        let mut found = room(&widths, setback);
        let mut sections = std::borrow::Cow::Borrowed(sections);
        if found.is_none()
            && let Some(more) = self.denser(side, (on, way), DENSE)?
        {
            (widths, others) = self.widths(side, &rims, &more.sections, &mut beyond)?;
            found = room(&widths, setback);
            ends = [ends[0].max(more.range[0]), ends[1].min(more.range[1])];
            sections = more.sections.into();
        }
        // Neither what may count or not changes the answer, nor the least or the greatest this setback can be (the full
        // width stays where the strip's edge moves), or nothing can be told.
        let told = |w: &[Vec<Width>; 2], ends: [f64; 2], doubt: f64| {
            let at = [setback, ends[0], ends[1]];
            found.is_some()
                && w.iter()
                    .all(|w| at.iter().all(|&s| room_there(w, s, doubt) == found))
        };
        let mut sure = told(&others, ends, 0.0);
        // that there is room is asked between the places too, where a bound can say it
        if sure && found == Some(Room::Narrow) {
            if let Some(way) = way {
                let doubt =
                    self.between(side, &rims, (&sections, ends, way), &beyond, &mut others)?;
                sure = told(&others, ends, doubt);
                if !sure
                    && let Some(more) = self.denser(side, (on, Some(way)), FINER)?
                    && more.proved
                {
                    (_, others) = self.widths(side, &rims, &more.sections, &mut beyond)?;
                    ends = [ends[0].max(more.range[0]), ends[1].min(more.range[1])];
                    let at = (more.sections.as_slice(), ends, way);
                    let doubt = self.between(side, &rims, at, &beyond, &mut others)?;
                    sure = told(&others, ends, doubt);
                }
            } else {
                self.proved = false;
            }
        }
        let width = median(widths).unwrap_or(0.0);
        let [least, most] = others.map(|w| median(w).unwrap_or(0.0));
        Ok(Span {
            width,
            share: [ends[0] / most, ends[1] / least],
            room: found.unwrap_or(Room::Unclear),
            told: sure,
        })
    }

    /// The setback of `side` read again at `least` places or more; `None` where one of them can't be read, or has none.
    fn denser(
        &mut self,
        side: &Side<'a>,
        (on, way): ([&Read; 2], Option<(Motion, f64)>),
        least: usize,
    ) -> Result<Option<Setback>, BodyqError> {
        let least = least.div_ceil(side.rails.len().max(1));
        let mut places = Vec::new();
        for rail in &side.rails {
            let Some(near) = self.across(rail) else {
                continue;
            };
            if let Some(more) = self.rail(rail.edge, [near, rail.face], least)? {
                if !more.whole {
                    return Ok(None);
                }
                places.extend_from_slice(&more.places);
            }
        }
        let more = self.setback(&places, on, way, &side.rails)?;
        self.sure &= more.as_ref().is_none_or(|x| x.sure);
        Ok(more)
    }

    /// Widens `all`, the least and the greatest widths at `sections`, to what they can be on any section between those, and
    /// says how much longer than read the run can be.
    fn between(
        &mut self,
        side: &Side<'a>,
        rims: &[Rim<'_>],
        (sections, ends, way): (&[Section], [f64; 2], (Motion, f64)),
        beyond: &Beyond,
        all: &mut [Vec<Width>; 2],
    ) -> Result<f64, BodyqError> {
        let [least, most] = all;
        for ((place, ..), (low, high)) in sections.iter().zip(least.iter_mut().zip(most)) {
            self.pay(count(rims))?;
            if let Some([a, b]) = self.reaches(side, rims, (place, ends), way, beyond)? {
                (low.0, high.0) = (low.0.min(a), high.0.max(b));
            }
        }
        Ok(sections.iter().map(|(p, ..)| p.longer).sum())
    }

    /// The face on the other side of `rim`'s edge.
    fn across(&self, rim: &Rim<'_>) -> Option<FaceId> {
        let mut fins = self.body.edge(rim.edge)?.fins().map(|n| n.face);
        fins.find(|f| *f != rim.face)
    }

    /// How far along the face that is measured its edge `rim` may lie from where the face behind it meets that one: the
    /// most at any place read. At the tip of a cone an edge has no such place, and its others say it.
    fn lies(&mut self, rim: &Rim<'_>) -> Result<f64, BodyqError> {
        let rail = match self.across(rim) {
            Some(own) => self.rail(rim.edge, [rim.face, own], 0)?,
            None => None,
        };
        let Some(rail) = rail.filter(|r| !r.places.is_empty()) else {
            self.sure = false;
            return Ok(0.0);
        };
        self.pay(rail.places.len())?;
        Ok(rail.places.iter().map(|p| p.drawn).fold(0.0, f64::max))
    }

    /// The full width of `side` on each of `sections`, with its weight: the setback there, the face to the first of its
    /// edges `rims`, and what counts beyond that one. Then the least and the greatest it can be there.
    fn widths(
        &mut self,
        side: &Side<'a>,
        rims: &[Rim<'_>],
        sections: &[Section],
        beyond: &mut Beyond,
    ) -> Result<Widths, BodyqError> {
        let mut widths = Vec::new();
        let mut others = [Vec::new(), Vec::new()];
        for &(place, along, setback) in sections {
            let mut found: Vec<(f64, Point3, &Rim<'_>)> = Vec::new();
            for r in rims {
                for q in self.cuts(r, place.at, along)? {
                    if (q - place.at).dot(place.into) > self.approx {
                        found.push((place.at.distance(q), q, r));
                    }
                }
            }
            self.pay(found.len())?;
            found.sort_by(|p, q| {
                let by = |r: &Rim<'_>| (r.face, r.edge);
                p.0.total_cmp(&q.0).then(by(p.2).cmp(&by(q.2)))
            });
            let mut wide = None;
            let mut can = None;
            for (d, q, rim) in found {
                let mid = place.at + (q - place.at) * 0.5;
                let Some((on, _)) = self.foot(&side.read.surface, None, mid)? else {
                    self.sure = false;
                    continue;
                };
                if on.distance(mid) <= ALONG * d {
                    let behind = rim.face;
                    let cut = if let Some(&cut) = beyond.cuts.get(&behind) {
                        cut
                    } else {
                        let cut = self.cut_back(side, behind)?;
                        beyond.cuts.insert(behind, cut);
                        cut
                    };
                    self.sure &= cut.whole;
                    self.proved &= cut.proved;
                    let lies = if let Some(&lies) = beyond.edges.get(&rim.edge) {
                        lies
                    } else {
                        let lies = self.lies(rim)?;
                        beyond.edges.insert(rim.edge, lies);
                        lies
                    };
                    let bare = setback + d;
                    wide = Some(cut.full(bare));
                    let counts = cut.can_be(bare, lies);
                    can = Some(counts);
                    break;
                }
            }
            // a face that closes on itself ends nowhere: as far as its edges reach
            let wide = if let Some(d) = wide {
                d
            } else {
                let mut far = 0.0_f64;
                for points in rims.iter().flat_map(|r| r.run.points.chunks(BLOCK)) {
                    self.pay(points.len())?;
                    let off = points.iter().map(|(_, q)| q.distance(place.at));
                    far = off.fold(far, f64::max);
                }
                setback + far
            };
            widths.push((wide, place.weight));
            let can = can.unwrap_or([wide; 2]);
            for (all, other) in others.iter_mut().zip(can) {
                all.push((other, place.weight));
            }
        }
        Ok((widths, others))
    }

    /// How far `behind`, a strip or a round on an edge of `side`, has cut it back from its virtual edge with
    /// the face beyond: 0 where there is no such edge, or more than one.
    fn cut_back(&mut self, side: &Side<'a>, behind: FaceId) -> Result<Cut, BodyqError> {
        self.pay(1)?;
        if let Some(&known) = self.known.cuts.get(&(side.name, behind)) {
            return Ok(known);
        }
        let cut = self.cut_back_read(side, behind)?;
        self.known.cuts.insert((side.name, behind), cut);
        Ok(cut)
    }

    fn cut_back_read(&mut self, side: &Side<'a>, behind: FaceId) -> Result<Cut, BodyqError> {
        let faces = self.joined(behind)?;
        let beside = self.beside(&faces)?;
        self.pay(beside.len())?;
        let Some(own) = beside.iter().position(|s| side.faces.contains(&s.name)) else {
            return Ok(Cut::NONE);
        };
        let mut found: Option<f64> = None;
        let (mut whole, mut sure, mut most) = (true, true, 0.0_f64);
        let mut proved = true;
        let mut range = [f64::INFINITY, 0.0];
        let mut corner = range;
        // the greatest of the least and the least of the greatest that the setbacks can be
        let (mut reached, mut least) = (0.0_f64, f64::INFINITY);
        for (i, beyond) in beside.iter().enumerate() {
            let Some(own) = beside.get(own).filter(|_| i != own) else {
                continue;
            };
            let Some(fit) = self.corner(own, beyond)? else {
                continue;
            };
            let d = fit.setbacks[0];
            whole &= own.whole && beyond.whole;
            sure &= fit.sure;
            proved = match fit.way {
                Some((way, _)) if proved => self.all_carried(way, &[own, beyond])?,
                _ => false,
            };
            most = most.max(d);
            let [[low, high], _] = fit.ranges;
            range = [range[0].min(low), range[1].max(high)];
            (reached, least) = (reached.max(low), least.min(high));
            let [[low, high], _] = fit.corners;
            corner = [corner[0].min(low), corner[1].max(high)];
            found = Some(found.map_or(d, |x| x.min(d)));
        }
        // two that differ are no one setback, unless one of them may be none, or they are the same for all that is known
        let one =
            found.filter(|x| !sure || most - x <= SAME * most || reached - least <= SAME * most);
        sure &= found.is_none_or(|x| most - x <= SAME * most);
        let (Some(back), Some(own)) = (one, beside.get(own)) else {
            return Ok(Cut { whole, ..Cut::NONE });
        };
        // a round along the whole run, a strip along the whole, or it can't be told
        self.pay(own.places.len())?;
        let mut smooth = [false; 2];
        for p in own.places.iter().filter(|p| p.weight > 0.0) {
            smooth = [smooth[0] | p.smooth[0], smooth[1] | p.smooth[1]];
        }
        // between the places it is known to be the same only where one motion carries both into themselves
        for &face in &faces {
            let round = self.surface(face)?.surface;
            let way = self.motion([&own.read.surface, &round], &own.rails)?;
            proved = match way {
                Some((way, _)) if proved => self.all_carried(way, &[own])?,
                _ => false,
            };
        }
        Ok(Cut {
            back,
            range,
            corner,
            smooth,
            whole,
            sure,
            proved,
        })
    }

    /// Whether the strip and `near`, a face beside it, are two strips side by side (module docs, 5): cut off the
    /// corner of `far` and a face behind `near`, or `near` as much a chamfer as the strip, whose room and
    /// shares are `own`.
    fn side_by_side(
        &mut self,
        strip: &[FaceId],
        own: (Room, [[f64; 2]; 2], f64),
        near: &Side<'a>,
        far: &Side<'a>,
    ) -> Result<bool, BodyqError> {
        let beside = self.beside(&near.faces)?;
        self.pay(beside.len() * strip.len())?;
        let at = beside.iter().position(|s| strip.contains(&s.name));
        for (i, behind) in beside.iter().enumerate() {
            if at == Some(i) || far.faces.contains(&behind.name) {
                continue;
            }
            self.pay(1)?;
            if !crossing(far, behind, self.zone())
                && let Some(fit) = self.corner(far, behind)?
            {
                let spans = self.spans(far, behind, &fit, strip)?;
                if spans.iter().all(Span::may_be_narrow) {
                    return Ok(true);
                }
            }
            if own.0 == Room::Narrow
                && let Some(it) = at.and_then(|i| beside.get(i))
                && !crossing(it, behind, self.zone())
                && let Some(fit) = self.corner(it, behind)?
                // on the strip a setback of twice its width is more than NARROW of what is added to that, at most as much again
                && fit.setbacks[0] <= 2.1 * own.2

                && self.straight(&near.faces, it, behind, &fit)?.is_some()
            {
                let spans = self.spans(it, behind, &fit, &near.faces)?;
                let shares = spans.each_ref().map(|x| x.share);
                if spans.iter().all(Span::may_be_narrow) && !narrower(own.1, shares) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl Work<'_, '_> {
    /// Where the plane through `p` square to `along` cuts the edge of `rim`.
    fn cuts(&mut self, rim: &Rim<'_>, p: Point3, along: Vec3) -> Result<Vec<Point3>, BodyqError> {
        let height = |q: Point3| along.dot(q - p);
        let mut out = Vec::new();
        let curve = rim.run.curve;
        for (i, pair) in rim.run.points.windows(2).enumerate() {
            if i.is_multiple_of(BLOCK) {
                self.pay((rim.run.points.len() - i).min(BLOCK))?;
            }
            let [(t0, a), (t1, b)] = pair else { continue };
            let (ha, hb) = (height(*a), height(*b));
            if (ha > 0.0) == (hb > 0.0) {
                continue;
            }
            if matches!(curve, Curve::Line(_)) {
                out.push(*a + (*b - *a) * (ha / (ha - hb)));
                continue;
            }
            let (mut lo, mut hi) = (*t0, *t1);
            self.pay(CUT_HALVINGS)?;
            for _ in 0..CUT_HALVINGS {
                let mid = 0.5 * (lo + hi);
                if (height(curve.point(mid)) > 0.0) == (ha > 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(curve.point(0.5 * (lo + hi)));
        }
        Ok(out)
    }

    /// The point of `side`'s edges with the strip nearest `p` in its section.
    fn nearest(
        &mut self,
        side: &Side<'_>,
        p: Point3,
        along: Vec3,
    ) -> Result<Option<Point3>, BodyqError> {
        let mut near: Option<Point3> = None;
        for r in &side.rails {
            for q in self.cuts(r, p, along)? {
                if near.is_none_or(|n| q.distance(p) < n.distance(p)) {
                    near = Some(q);
                }
            }
        }
        Ok(near)
    }
}

/// The points of `rims`, each read once for every section.
fn count(rims: &[Rim<'_>]) -> usize {
    rims.iter().map(|r| r.run.points.len()).sum()
}

/// A place with its virtual edge point `v` and setback `d`.
struct Met {
    edge: EdgeId,
    at: Point3,
    v: Point3,
    t: f64,
    d: f64,
    off: f64,
    drawn: f64,
}

/// The distance from `x` to the segment from `a` to `b`.
fn off_segment(x: Vec3, a: Vec3, b: Vec3) -> f64 {
    let d = b - a;
    let all = d.dot(d);
    let s = if all > 0.0 {
        ((x - a).dot(d) / all).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (x - (a + d * s)).length()
}

/// The value that half of the weight lies below. Between two values it is read on the line between
/// them, so that it moves little where the places are others along the same run (a seam elsewhere).
fn median(mut of: Vec<(f64, f64)>) -> Option<f64> {
    of.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = 0.5 * of.iter().map(|x| x.1).sum::<f64>();
    let (mut sum, mut before) = (0.0, None);
    for &(x, weight) in &of {
        let at = sum + 0.5 * weight;
        if at >= half {
            return Some(match before {
                Some((y, from)) if at > from => y + (x - y) * ((half - from) / (at - from)),
                _ => x,
            });
        }
        (sum, before) = (sum + weight, Some((x, at)));
    }
    before.map(|(x, _)| x)
}

/// `s`, a procedural surface as the net it is drawn by: a definition is carried on and dropped to by
/// work of its own that no caller here could bound.
fn drawn(s: &Surface) -> Surface {
    match s {
        Surface::Procedural(p) => Surface::Nurbs(Arc::clone(p.shared_net())),
        _ => s.clone(),
    }
}

/// Whether a way over a surface with the partials `jet` that makes one whole one of `steps` in `u` or in `v` is at least
/// `reach` long: its speed is at least the least singular value of the two partials, each times its step.
fn goes_far(jet: &Jet, [du, dv]: [f64; 2], reach: f64) -> bool {
    let across = jet.su.cross(jet.sv);
    let area = across.dot(across).lo.max(0.0).sqrt() * du * dv;
    let all = jet.su.dot(jet.su).hi * du * du + jet.sv.dot(jet.sv).hi * dv * dv;
    area >= reach * all.sqrt()
}

/// The greatest curvature that a surface with the partials `jet` can have, by the sizes they can take.
fn steepest(jet: &Jet) -> f64 {
    let across = jet.su.cross(jet.sv);
    let (u, v) = (
        jet.su.dot(jet.su).lo.max(0.0).sqrt(),
        jet.sv.dot(jet.sv).lo.max(0.0).sqrt(),
    );
    let area = across.dot(across).lo.max(0.0).sqrt();
    let bend = |d: Vec3<Ivl>| d.dot(across).mag() / area;
    let twist = bend(jet.suv) / (u * v);
    let rows = (bend(jet.suu) / (u * u) + twist).max(bend(jet.svv) / (v * v) + twist);
    // the two partials may stand aslant: the length of `a su + b sv` is at least that part of the two lengths
    let cos = jet.su.dot(jet.sv).mag() / (u * v);
    if area > 0.0 && cos < 1.0 {
        rows / (1.0 - cos)
    } else {
        f64::INFINITY
    }
}

/// The distance from each point to the next.
fn chords(points: &[(f64, Point3)]) -> impl Iterator<Item = f64> {
    points.windows(2).map(|p| match p {
        [(_, a), (_, b)] => a.distance(*b),
        _ => 0.0,
    })
}

/// The parameter `s` (0 to 1) of the way along `interval`.
fn within(interval: &Extent1d, s: f64) -> f64 {
    interval.min() * (1.0 - s) + interval.max() * s
}
