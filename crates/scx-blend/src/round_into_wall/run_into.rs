// Written for solidcorex. Apache-2.0.
//! A blend that runs on into the wall that stands at its end, where another wall meets it there (row
//! `PF13029`, issue #3759).
//!
//! A post stands beside a plate's edge and is higher than the plate. The wall `W` over the plate's top `A`
//! has its foot in the pick's end `v`; the wall `F` in front of the plate's side `B` meets that side in
//! `v`, and the two meet in a crease. Where the crease runs up from `v` in the plane of `B`, `F` stands in
//! front of the plate only: over the plate, and carried down into it, the post is `W` alone. Neither
//! `F` carried on into the plate nor its tangent plane bounds anything there, and what they would keep of
//! the plate out of `W` is a fin no wall stands on.
//!
//! So at such an end what stands before `B` is taken away beside the pick ([`Past::front`]) and given
//! back after the blend, the pick runs on past `v` into the post, and `W`'s own column gives back what the
//! blend took of it there. The column of `F`, where one is planned, is left out: it would give back the fin.
//!
//! The blend has to end within `W`'s column: its whole section does so over the far half of the length it
//! runs on ([`LENGTHS`], the first that holds, read before the blend). And what an upright column gives back of
//! the plate has to lie under the post ([`Place::covered`]): a column is bounded by the walls of its own feet,
//! and where the plate's end cuts the post's foot in two it holds plate that no post stands on. That is read
//! where the cut goes and nowhere else, by the part's own edges. Where no length
//! holds (a thin or a leaning post), the route is what it was if neither `F` carried on nor the column keeps such plate
//! beside the pick; if one does, or that is not told, the route is not taken.
//!
//! One more end is read here (row `PF13233`, issue #3967), before the blend ([`beside_widening`]): the
//! crease leaves the plane of `B`, for `W` is a cone ([`Stands`]). It is then planned as its own solid, for such an end
//! alone. `W` is the post, whatever `F` would keep behind `B`; only in a convex corner that comes in under `A` it is
//! what lies behind both.
//!
//! Two flat walls of which one or both lean (row `PF13565`, issue #4291) are such an end too, where their corner is convex
//! and neither holds alone over the blend's section: the post is what lies behind both, and the blend runs on until it
//! is behind both. The corner is read from either face of the pick and is one end. A cone that narrows upwards
//! and is cut by an upright front (row `PF13634`, issue #4334) is one too; cones stored as nets keep the blend's own corner,
//! as before. The walls have to meet in the pick's end
//! itself: a corner a little before the plate's side is not read.
//! Nets proved to be planes are put on those first, wherever flat walls stand at the pick's end ([`Beside::FlatNets`]).
//! An end that the blend closes by itself on both walls keeps that, and one request with an end that holds one wall's
//! whole plane ([`Beside::Held`]) is not built.
//!
//! An `F` that stands on the plate itself, up to a wall set back behind it, is no such end: there the blend's end is
//! the caller's choice ([`crate::EndStyle`]).
//!
//! All ends are decided before a column goes: `F`'s goes only where the blend runs on at every pick's end it
//! has, and an end that then has to keep its column does not run on either. So the order of the picks says nothing.
//!
//! What `W`'s column gives back past the pick's end, for a blend that ends there, is left out too: this
//! one runs on, and behind the post's far side the plate is rounded as it is before it.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, NoItems};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Loop, Place as Place2, Region, RegionBooleanError, RegionOp, Segment};
use scx_surface::Surface;

use super::{
    Boxed, Cut, GROW, Hull, Pick, REACH, RoundWall, WallColumn, column_above, end_vertex, ends,
    leaving, way_seen,
};
use crate::balance::{noted, on_balance};
use crate::carry_on::{stopped, stops};
use crate::corner::{BlendOptions, SurfaceExtension, extension_at_by};
use crate::edge_reach::{Found, Framed, Piece, poles};
use crate::fill_past_rim::{SQUARE, frame_square_to, seen};
use crate::insert::InsertError;
use crate::opening::pay;
use crate::past_opening::{faces_of, prism};
use crate::plan::BlendAsk;

/// How far past the pick's end the blend may run on, in its reaches: the longest first.
const LENGTHS: [f64; 3] = [REACH, 0.5 * REACH, 0.25 * REACH];

/// How much farther than it runs on, in its reaches, the post still has to hold a blend's section: where the post ended with the
/// blend, its edge would join the one past the post.
const MORE: f64 = 0.0625;

/// How far apart two flat walls may meet the pick's line for the corner to be on both, in the approximation tolerance: a
/// corner further off is the route's, which takes each wall by its own plane.
const ON_BOTH: f64 = 0.1;

/// How far over and under the plate's face its edges are looked for, in the blend's reaches: no farther than half
/// the post's height over the plate.
const LAYER: f64 = 0.0625;

/// An end where the blend runs on into the wall.
pub(super) struct Past {
    /// The pick's end.
    pub vertex: VertexId,
    /// `W`'s foot there.
    pub foot: EdgeId,
    /// What `W`'s column keeps of the plate, where that is not its own.
    pub above: Option<Brep>,
    /// The box before the pick's other face whose material is taken away for the blend.
    pub front: Brep,
    /// The pick.
    pub pick: EdgeId,
    /// Where the pick's cut ends past its end, and the way the pick runs there: of a straight pick at a corner of two walls
    /// or of a wall and a front.
    pub cut_end: Option<(Point3, Vec3)>,
}

impl Past {
    /// The box `band` of a cut, as far as it goes here where it is this pick's.
    pub fn ended(&self, pick: EdgeId, band: Boxed) -> Boxed {
        match self.cut_end {
            Some(end) if pick == self.pick => ends_at(band, end),
            _ => band,
        }
    }
}

/// What the walls at the picks' ends come to.
pub(super) enum Into {
    /// The blend runs on at these ends (none: as the columns were), and these columns, by place, are left out.
    Runs(Vec<Past>, BTreeSet<usize>),
    /// A wall would keep what is not the post's, or that is not told: the route is not taken.
    Untold,
}

/// A pick's end as the module says, read.
struct Place {
    vertex: VertexId,
    pick: EdgeId,
    at: Point3,
    /// The end on the pick's own line, which lies in both its faces: the vertex may stand off them by its accuracy.
    on_line: Point3,
    /// Whether the pick is straight.
    straight: bool,
    /// The unit direction in which the pick runs on past the end, and the pick's length.
    on: Vec3,
    length: f64,
    /// The outward normals of the face the wall stands over (`A`) and of the pick's other one (`B`).
    up: Vec3,
    out: Vec3,
    /// Along `A` and `B` away from the pick, into the part.
    into: Vec3,
    down: Vec3,
    reach: f64,
    /// How high the crease stands over `A`.
    height: f64,
    /// `W`'s column, by place.
    column: usize,
    side: FaceId,
    /// `F`, and its foot on `side`.
    front: FaceId,
    foot: EdgeId,
    /// `W`'s foot from the end.
    stood: EdgeId,
    /// How `F` and `W` stand to the plate.
    stands: Stands,
    /// How far past the end two flat walls that lean still cross the blend's section; 0 for others.
    crossed: f64,
    /// Where two flat walls that lean end the blend, at the far corners of its section.
    ended: Option<[Point3; 2]>,
    /// Whether two flat walls that lean both cut the blend's own end, without this route ([`crate::free_cap::cut_by_both`]).
    both: bool,
}

/// How the front wall `F` stands to the plate at a pick's end.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Stands {
    /// Before it: the crease with `W` runs up in the plane of the plate's side.
    Before,
    /// Before it, and over it above `A`: the post widens upwards, and the crease leans in over the plate.
    Over,
    /// Before it over `A`, and carried on, on it under `A`, where the corner of the two is convex: the post is what
    /// lies behind both, and `F` is the plane of this outward normal.
    Under(Vec3),
}

impl Place {
    /// How far past the end the blend may run on, the longest first.
    fn lengths(&self) -> [f64; 3] {
        // flat walls turned far towards the pick: from where they hold the whole section, and a little
        if self.crossed.is_finite() && 2.0 * self.crossed >= LENGTHS[0] * self.reach {
            [3.0, 2.5, 2.1].map(|l| l * self.crossed)
        } else {
            LENGTHS.map(|l| l * self.reach)
        }
    }

    /// The flat walls, each by a point and its outward normal, that end the post on its far side, where the next edge of the
    /// part on the line of a straight pick begins, `over` the face the post is read over: those alone that the blend's section
    /// could come out through over the longest of its lengths.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: PF13565: at each end at a corner that a blend may run on into, a walk of the part's edges, and the walls' normals at the next corner
    fn far_walls(
        &self,
        body: &Brep,
        over: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<(Point3, Vec3)>, InsertError> {
        if !self.straight {
            return Ok(Vec::new());
        }
        let tol = body.resolution().approx().mm();
        // (a post across the whole part leaves the edge past it between two other faces)
        let mut next: Option<(f64, VertexId, EdgeId)> = None;
        for e in body.edges() {
            pay(budget, cx.stop)?;
            if e.id() == self.pick {
                continue;
            }
            let along = e.ends().map(|v| {
                let d = body.vertex(v)?.point() - self.on_line;
                let along = d.dot(self.on);
                ((d - self.on * along).length() <= tol).then_some(along)
            });
            let ([Some(a), Some(b)], [v, w]) = (along, e.ends()) else {
                continue;
            };
            let (along, v) = if a < b { (a, v) } else { (b, w) };
            if along > tol && next.is_none_or(|(least, ..)| along < least) {
                next = Some((along, v, e.id()));
            }
        }
        let Some((_, v, e)) = next else {
            return Ok(Vec::new());
        };
        let Some(vertex) = body.vertex(v) else {
            return Ok(Vec::new());
        };
        let past = faces_of(body, e);
        let mut walls = BTreeSet::new();
        for g in vertex.edges().map(scx_brep::Edge::id) {
            pay(budget, cx.stop)?;
            if g != e {
                walls.extend(faces_of(body, g));
            }
        }
        let p = vertex.point();
        let longest = self.lengths()[0] + MORE * self.reach;
        let mut out = Vec::new();
        for f in walls
            .into_iter()
            .filter(|f| *f != over && *f != self.side && !past.contains(f))
        {
            let n = outward(body, f, p, budget, cx)?;
            let Some(n) = n.filter(|n| n.dot(self.on) > 0.0) else {
                continue;
            };
            let corners = [Vec3::ZERO, self.into * self.reach, self.down * self.reach];
            let before = |c: Vec3| (self.on_line + self.on * longest + c - p).dot(n) > 0.0;
            if corners.into_iter().any(before) {
                out.push((p, n));
            }
        }
        Ok(out)
    }

    /// Whether the post is so thin that the two flat walls end the blend past its far side, where nothing of it stands.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn past_a_thin_post(
        &self,
        body: &Brep,
        over: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(ends) = self.ended else {
            return Ok(false);
        };
        let tol = body.resolution().approx().mm();
        let far = self.far_walls(body, over, budget, cx)?;
        Ok(far
            .into_iter()
            .any(|(p, n)| ends.iter().any(|e| (*e - p).dot(n) > tol)))
    }

    /// Where the cut of a straight pick ends that runs on `to` past this end, and the way the pick runs there: what stands
    /// before the pick's side is taken away as far as that, so there the blend ends, square to the pick.
    fn cut_end(&self, to: f64) -> Option<(Point3, Vec3)> {
        let under = matches!(self.stands, Stands::Under(_));
        (under && self.straight).then(|| (self.on_line + self.on * to, self.on))
    }

    /// Whether `other` is the same end read from the pick's other face, its wall this one's front.
    fn is_twin(&self, other: &Self) -> bool {
        (self.pick, self.vertex) == (other.pick, other.vertex)
            && self.stood == other.foot
            && self.foot == other.stood
    }

    /// The triangle that holds the blend's section, over `span` along the pick past its end.
    fn sections(
        &self,
        span: [f64; 2],
        paid: Paid<'_, '_, '_>,
    ) -> Result<Option<Brep>, InsertError> {
        let Some(frame) = frame_square_to(self.at, self.on) else {
            return Ok(None);
        };
        let r = self.reach;
        let corners = [self.at, self.at + self.into * r, self.at + self.down * r];
        block(&frame, ring(&frame, &corners), span, paid)
    }

    /// Whether the post stands over all the plate that the upright `column` keeps where the blend cuts: beside the
    /// pick, and to `to` past its end. `false` also where that is not told.
    ///
    /// Bare plate there ends at an edge of the part or at the column's own foot, on whose inner side the post
    /// stands. So no edge near the plate's face may enter the place by more than the resolution ([`Kept::enters`]), and
    /// then each piece of the place is covered whole or not at all: one point tells.
    fn covered(
        &self,
        body: &Brep,
        column: &WallColumn,
        to: f64,
        (left, cx): Paid<'_, '_, '_>,
    ) -> Result<bool, InsertError> {
        let zone = 2.0 * body.resolution().approx().mm();
        let thick = (0.5 * self.height).min(self.reach * LAYER);
        let frame = &column.frame;
        let kept = Kept {
            rings: core::iter::once(&column.outer)
                .chain(&column.holes)
                .collect(),
            at: seen(frame, self.at),
            sides: [
                (way_seen(frame, self.on), [-self.length, to]),
                (way_seen(frame, self.into), [0.0, self.reach]),
            ],
            thick,
            zone,
        };
        let edges = noted(left, cx, |left, cx| {
            body.edges_by(|units| (0..units).try_for_each(|_| pay(left, cx.stop)))
        })?;
        for e in edges {
            pay_all(1 + column.feet.len(), left, cx)?;
            // the column's own feet are its outline
            let foot = column.feet.contains(&e.id());
            if !foot
                && noted(left, cx, |left, cx| {
                    kept.enters(body, e.id(), frame, left, cx)
                })?
            {
                return Ok(false);
            }
        }
        let res = cx.doc.resolution();
        let place = region_of(&kept.place(), &[], res, (&mut *left, &mut *cx))?;
        let holes: Vec<&[Segment]> = column.holes.iter().map(Vec::as_slice).collect();
        let region = region_of(&column.outer, &holes, res, (&mut *left, &mut *cx))?;
        let (Some(place), Some(region)) = (place, region) else {
            return Ok(false);
        };
        let pieces = noted(left, cx, |left, cx| {
            scx_planar::boolean(
                &[&region],
                &[&place],
                RegionOp::Intersect,
                res,
                left,
                cx.stop,
            )
        });
        let pieces = match pieces {
            Ok(pieces) => pieces,
            Err(RegionBooleanError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(RegionBooleanError::Stopped) => return Err(InsertError::Stopped),
            // a spline side
            Err(RegionBooleanError::GeneralCurve) => {
                return Self::by_feet(body, column, (&kept, &region), (left, cx));
            }
            Err(_) => return Ok(false),
        };
        for piece in pieces {
            let outer = piece.region.outer().segments();
            if narrow(outer, zone, (&mut *left, &mut *cx))? {
                continue;
            }
            // an edge may lie up to a zone within the piece's sides, so it could part the piece at a neck of
            // two zones: a piece with one, or with no point that far within, is not told
            let holes: Vec<&[Segment]> = piece.region.holes().iter().map(Loop::segments).collect();
            let Some(wide) = Resolution::new(Length::from_mm(2.0 * zone)) else {
                return Ok(false);
            };
            let Some(whole) = region_of(outer, &holes, wide, (&mut *left, &mut *cx))? else {
                return Ok(false);
            };
            let p = noted(left, cx, |left, cx| {
                whole.interior_point_until(|| pay(left, cx.stop))
            })?;
            let Some(p) = p else {
                return Ok(false);
            };
            if bare(body, column, (p, thick), (&mut *left, &mut *cx))? != Some(false) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// [`Self::covered`], once no other edge enters the place, for a column with a spline side, which no exact Boolean of
    /// regions takes. The post stands on the inner side of the column's feet, so a piece of the place with a foot
    /// on its rim is covered. Where only feet bound the column within the place, a piece without one is the whole
    /// place, and its middle tells. `false` where a straight side of the outline enters the place, for that may be no
    /// foot.
    fn by_feet(
        body: &Brep,
        column: &WallColumn,
        (kept, region): (&Kept<'_>, &Region),
        (left, cx): Paid<'_, '_, '_>,
    ) -> Result<bool, InsertError> {
        if !column.holes.is_empty() {
            return Ok(false);
        }
        let sides = &column.outer;
        pay_all(sides.len() * (1 + 2 * column.feet.len()), left, cx)?;
        let straight = |s: &Segment| matches!(s, Segment::Line { .. });
        if sides
            .iter()
            .any(|s| straight(s) && kept.crossed_by(s.start(), s.end()))
        {
            return Ok(false);
        }
        // the curved sides are the feet and nothing carried on from them: each run of them ends in ends of feet
        let of_foot = |p: Point2| {
            let ends = column.feet.iter().filter_map(|g| ends(body, *g)).flatten();
            let mut points = ends.filter_map(|v| body.vertex(v));
            points.any(|v| (seen(&column.frame, v.point()) - p).length() <= kept.zone)
        };
        for (s, next) in sides.iter().zip(sides.iter().cycle().skip(1)) {
            if straight(s) != straight(next) && !of_foot(s.end()) {
                return Ok(false);
            }
        }
        let middle = kept.middle();
        pay_all(sides.len(), left, cx)?;
        match region.classify(middle) {
            Ok(Place2::Outside) => Ok(true),
            Ok(Place2::Inside) => {
                Ok(bare(body, column, (middle, kept.thick), (left, cx))? == Some(false))
            }
            // on the outline, or not told
            Ok(Place2::Boundary) | Err(_) => Ok(false),
        }
    }

    /// [`Self::before`], made; `None` where another pick's cut lies in it, for it is given back whole. `ran` are the ends
    /// that run on, and how far: the cut of their pick ends there ([`ends_at`]).
    fn taken_away(
        &self,
        body: &Brep,
        to: f64,
        column: &WallColumn,
        (each, cuts, ran): (&[Pick], &[Cut], &[(&Self, f64)]),
        (left, cx): Paid<'_, '_, '_>,
    ) -> Result<Option<Brep>, InsertError> {
        let Some((frame, outline, span)) = self.before(body, (to, column.carried.is_some())) else {
            return Ok(None);
        };
        let Some(hull) = Boxed::of_outline(&frame, &outline, span).map(|b| Hull::from(&b)) else {
            return Ok(None);
        };
        for (p, q) in each.iter().zip(cuts) {
            pay_all(1, left, cx)?;
            if p.edge == self.pick || !q.meets(&hull, -column.tolerance) {
                continue;
            }
            // perf: PF13565: where the whole of another pick's cut meets the box alone: its ends looked up
            pay_all(ran.len(), left, cx)?;
            let here = ran.iter().filter(|(at, _)| at.pick == p.edge);
            let band = here
                .filter_map(|(at, to)| at.cut_end(*to))
                .fold(q.band, ends_at);
            if Hull::from(&band).meets(&hull, -column.tolerance) {
                return Ok(None);
            }
        }
        block(&frame, outline, span, (left, cx))
    }

    /// The box before `side`, from [`GROW`] reaches beside the pick to `to` past its end, as deep along `side`
    /// and as far as the part goes. It starts from the pick's line: from the vertex it would leave a sliver beside
    /// `side` as thin as that stands off it.
    fn before(
        &self,
        body: &Brep,
        (to, carried): (f64, bool),
    ) -> Option<(Frame, Vec<Segment>, [f64; 2])> {
        let frame = frame_square_to(self.on_line, self.out)?;
        let corners = body.bounding_box()?.corners();
        let far = corners.iter().map(|c| (*c - self.on_line).dot(self.out));
        let far = far.fold(0.0_f64, f64::max) + self.reach;
        let grown = GROW * self.reach;
        // what stands over `A` is taken away already; a slanted `A` leaves a wedge under it
        let square = self.up.dot(self.out).abs() <= SQUARE;
        let top = if carried {
            // a wall's own solid takes away itself alone: the front goes to its top
            let high = corners.iter().map(|c| (*c - self.on_line).dot(self.up));
            -(high.fold(0.0_f64, f64::max) + self.reach)
        } else if square {
            0.0
        } else {
            -grown
        };
        let at = |x: f64, s: f64| self.on_line + self.on * x + self.down * s;
        let corners = [
            at(-grown, top),
            at(to, top),
            at(to, grown),
            at(-grown, grown),
        ];
        Some((frame, ring(&frame, &corners), [0.0, far]))
    }
}

/// The region of `outer` and `holes` at `res`, its copies and its checks paid; `None` where it is none.
fn region_of(
    outer: &[Segment],
    holes: &[&[Segment]],
    res: Resolution,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<Region>, InsertError> {
    pay_all(holes.len(), left, cx)?;
    let sides = outer.len() + holes.iter().map(|h| h.len()).sum::<usize>();
    pay_all(sides, left, cx)?;
    let holes = holes.iter().map(|h| h.to_vec()).collect();
    let made = noted(left, cx, |left, cx| {
        Region::new_until(outer.to_vec(), holes, res, || pay(left, cx.stop))
    })?;
    Ok(made.ok())
}

/// Whether the loop `sides` is proved to lie in a strip no wider than `zone`, along the chord of one of its sides.
fn narrow(sides: &[Segment], zone: f64, (left, cx): Paid<'_, '_, '_>) -> Result<bool, InsertError> {
    // a curve of length `l` over a chord `c` lies within half of `sqrt(l^2 - c^2)` of the chord, counted on both sides of it
    let bow = |s: &Segment| {
        if let Segment::Line { .. } = s {
            return 0.0;
        }
        let (l, c) = (s.length_bound(), s.start().distance(s.end()));
        0.5 * ((l - c) * (l + c) + 16.0 * f64::EPSILON * l * l).sqrt()
    };
    pay_all(sides.len(), left, cx)?;
    let bows: Vec<f64> = sides.iter().map(bow).collect();
    if !bows.iter().all(|b| *b <= zone) {
        return Ok(false);
    }
    for s in sides {
        let Some(along) = (s.end() - s.start()).normalized() else {
            continue;
        };
        pay_all(sides.len(), left, cx)?;
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for (q, bow) in sides.iter().zip(&bows) {
            for p in [q.start(), q.end()] {
                let d = Vec2::from(along).cross(p - s.start());
                (lo, hi) = (lo.min(d - bow), hi.max(d + bow));
            }
        }
        if hi - lo <= zone {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the plate lies under the point `p` of the column's face and nothing over it, each read half `thick` off it;
/// `None` where a point does not tell.
fn bare(
    body: &Brep,
    column: &WallColumn,
    (p, thick): (Point2, f64),
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<bool>, InsertError> {
    let mut solid = [false; 2];
    for (on, z) in solid.iter_mut().zip([0.5 * thick, -0.5 * thick]) {
        let p = column.frame.to_world(Point3::new(p.x, p.y, z));
        let found = noted(left, cx, |left, cx| {
            scx_bodyq::classify_point(body, p, left, cx.stop)
        });
        *on = match found {
            Ok(PointClass::In(r)) => body.region(r).is_some_and(scx_brep::Region::is_solid),
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            _ => return Ok(None),
        };
    }
    Ok(Some(solid == [false, true]))
}

/// Where a column's plate lies beside a pick, in the column's frame.
struct Kept<'a> {
    /// The column's outline and its holes.
    rings: Vec<&'a Vec<Segment>>,
    /// The pick's end, and from it the unit directions along the pick and into the plate with the spans the cut has.
    at: Point2,
    sides: [(Vec2, [f64; 2]); 2],
    /// How far over and under the face edges are looked for.
    thick: f64,
    /// What is no wider than this is nothing.
    zone: f64,
}

impl Kept<'_> {
    /// The middle of the place.
    fn middle(&self) -> Point2 {
        let [(u, [a, b]), (w, [c, d])] = self.sides;
        self.at + u * (0.5 * (a + b)) + w * (0.5 * (c + d))
    }

    /// Whether the line from `a` to `b` enters the place by more than the zone.
    fn crossed_by(&self, a: Point2, b: Point2) -> bool {
        let mut span = [0.0_f64, 1.0_f64];
        for (way, [lo, hi]) in self.sides {
            let [x, y] = [a, b].map(|p| (p - self.at).dot(way));
            let (lo, hi) = (lo + self.zone, hi - self.zone);
            if x == y {
                if x <= lo || x >= hi {
                    return false;
                }
                continue;
            }
            let [s, t] = [lo, hi].map(|to| (to - x) / (y - x));
            span = [span[0].max(s.min(t)), span[1].min(s.max(t))];
        }
        // a span that is no number counts as one
        !matches!(span[0].partial_cmp(&span[1]), Some(o) if o.is_ge())
    }

    /// The rectangle the cut has on the face, counter-clockwise.
    fn place(&self) -> Vec<Segment> {
        let [(u, [a, b]), (w, [c, d])] = self.sides;
        let at = |x: f64, y: f64| self.at + u * x + w * y;
        let mut corners = [at(a, c), at(b, c), at(b, d), at(a, d)];
        if u.cross(w) < 0.0 {
            corners.reverse();
        }
        super::outline_of(&corners)
    }

    /// Whether the edge `e` lies in the column's plate where the cut goes, deeper than the zone: `false` only where
    /// enclosures of the whole curve prove it does not.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn enters(
        &self,
        body: &Brep,
        e: EdgeId,
        frame: &Frame,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(shape) = body.edge(e).map(scx_brep::Edge::shape) else {
            return Ok(true);
        };
        let sides: u64 = self.rings.iter().map(|r| r.len() as u64).sum();
        let EdgeShape::Curve { curve, .. } = shape else {
            // (its winding and its distance)
            for _ in 0..2 * sides {
                pay(budget, cx.stop)?;
            }
            // a cone's tip or a ball's pole, read as its point
            let at = body.edge(e).map(|e| frame.to_local(e.start().point()));
            return Ok(at.is_none_or(|p| {
                let flat = Point2::new(p.x, p.y);
                p.z.abs() < self.thick && self.within(flat) && !self.outside(flat, 0.0)
            }));
        };
        budget.charge(poles(curve) as u64)?;
        let Some(edge) = Framed::new(body, e, frame) else {
            return Ok(true);
        };
        // a piece read to a quarter of the zone lies within it of any side it crosses
        let read = edge.least_priced(
            0.25 * self.zone,
            budget,
            cx.stop,
            |at| edge.price(at).saturating_add(sides),
            |edge, at, piece| self.read(edge, at, piece),
        )?;
        Ok(read.is_some())
    }

    /// Whether `p` lies in the cut's rectangle, off its sides by more than the zone.
    fn within(&self, p: Point2) -> bool {
        self.sides.iter().all(|(way, [lo, hi])| {
            let x = (p - self.at).dot(*way);
            x > lo + self.zone && x < hi - self.zone
        })
    }

    /// Whether `p` is proved to lie out of the column by more than `by`.
    fn outside(&self, p: Point2, by: f64) -> bool {
        let mut windings = self.rings.iter().map(|r| scx_planar::loop_winding(r, p));
        let outer = windings.next().flatten();
        let holes: Option<Vec<i64>> = windings.collect();
        let out = outer == Some(0) || holes.is_some_and(|h| h.iter().any(|w| *w != 0));
        out && self.near(p).is_some_and(|d| d > by)
    }

    /// How near `p` the column's outline comes; `None` where a side does not tell.
    fn near(&self, p: Point2) -> Option<f64> {
        let mut sides = self.rings.iter().flat_map(|r| r.iter());
        sides.try_fold(f64::INFINITY, |d, s| Some(d.min(s.distance_to(p)?)))
    }

    /// What a piece of an edge is to [`Self::enters`].
    fn read(&self, edge: &Framed, over: [f64; 2], piece: &Piece) -> Found {
        let [x, y, z] = piece.spans;
        if z[1] < -self.thick || z[0] > self.thick {
            return Found::Clear;
        }
        for (way, [lo, hi]) in self.sides {
            let from = self.at.x * way.x + self.at.y * way.y;
            let [a, b] = edge.along(over, Vec3::new(way.x, way.y, 0.0));
            if b - from <= lo + self.zone || a - from >= hi - self.zone {
                return Found::Clear;
            }
        }
        let centre = Point2::new(0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]));
        let reach = centre.distance(Point2::new(x[1], y[1]));
        if self.outside(centre, reach) {
            return Found::Clear;
        }
        let near = self.near(centre);
        if near.is_some_and(|d| d + reach <= self.zone) {
            return Found::Clear;
        }
        // along a straight side: the distance from it is greatest at a corner of the box
        let corners = [(x[0], y[0]), (x[1], y[0]), (x[0], y[1]), (x[1], y[1])];
        let along = |s: &Segment| {
            matches!(s, Segment::Line { .. })
                && corners.iter().all(|&(x, y)| {
                    let d = s.distance_to(Point2::new(x, y));
                    d.is_some_and(|d| d <= self.zone)
                })
        };
        if self.rings.iter().flat_map(|r| r.iter()).any(along) {
            return Found::Clear;
        }
        let mid = Point2::new(piece.mid.x, piece.mid.y);
        let deep = piece.mid.z.abs() < self.thick
            && self.within(mid)
            && self.near(mid).is_some_and(|d| d > self.zone)
            && !self.outside(mid, 0.0);
        if deep {
            Found::At(0.0)
        } else {
            Found::Above(0.0)
        }
    }
}

/// The closed outline through `corners` in `frame`, counter-clockwise.
fn ring(frame: &Frame, corners: &[Point3]) -> Vec<Segment> {
    let mut at: Vec<Point2> = corners.iter().map(|p| seen(frame, *p)).collect();
    if let [a, b, .., z] = at.as_slice()
        && (*b - *a).cross(*z - *a) < 0.0
    {
        at.reverse();
    }
    let next = at.iter().cycle().skip(1);
    at.iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

/// The ends of the picks `each`, whose cuts reach `reaches`, where the module's walls stand.
fn places(
    body: &Brep,
    columns: &[WallColumn],
    (each, reaches, opts): (&[Pick], &[f64], &BlendOptions),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Place>, InsertError> {
    let mut out = Vec::new();
    for (p, &reach) in each.iter().zip(reaches) {
        pay(budget, cx.stop)?;
        let tol = body.resolution().approx().mm();
        if !straight(body, p.edge, tol, budget, cx)? {
            continue;
        }
        for v in ends(body, p.edge).into_iter().flatten() {
            for (i, c) in columns.iter().enumerate() {
                pay(budget, cx.stop)?;
                let cone = c
                    .carried
                    .as_ref()
                    .map(|c| (super::widens(&c.cone), c.inside));
                let wall = (c.face, &c.feet[..], cone);
                let end = (p.edge, v, reach, runs_on(opts, (p.edge, v)));
                out.extend(place(body, (i, wall), end, budget, cx)?);
            }
        }
    }
    Ok(out)
}

/// Whether the edge `e` is straight to within `tol`.
fn straight(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    let line = curve.line_within_paid(*interval, tol, || pay(budget, cx.stop))?;
    Ok(line.is_some())
}

/// A wall as [`place`] reads it: the face it stands on, its feet there, and where it is a cone the way it widens and whether the
/// material is inside it.
type Standing<'a> = (FaceId, &'a [EdgeId], Option<(Vec3, bool)>);

/// The end `v` of `pick` beside the wall of the `i`th column, where that is as the module says. A corner of two flat walls
/// is one only where the blend `runs` on there ([`runs_on`]).
fn place(
    body: &Brep,
    (i, (over, feet, cone)): (usize, Standing<'_>),
    (pick, v, reach, runs): (EdgeId, VertexId, f64, bool),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Place>, InsertError> {
    let tol = body.resolution().approx().mm();
    let sides = faces_of(body, pick);
    let (Some(vertex), Some(&side)) = (body.vertex(v), sides.iter().find(|f| **f != over)) else {
        return Ok(None);
    };
    if !sides.contains(&over) {
        return Ok(None);
    }
    // `W` by its foot here, `F` by its own, and the crease between them
    let mut wall = None;
    for &g in feet {
        pay(budget, cx.stop)?;
        if ends(body, g).is_some_and(|vs| vs.contains(&v)) {
            wall = faces_of(body, g)
                .into_iter()
                .find(|w| *w != over)
                .map(|w| (w, g));
        }
    }
    let Some((wall, stood)) = wall else {
        return Ok(None);
    };
    let (mut front, mut crease) = (None, None);
    for e in vertex.edges().filter(|e| e.id() != pick) {
        pay(budget, cx.stop)?;
        let on = faces_of(body, e.id());
        if on.contains(&side) {
            let other = on.into_iter().find(|f| *f != side);
            front = other.map(|f| (f, e.id()));
        } else if on.contains(&wall) && !on.contains(&over) {
            // (`W`'s own seam may run up from here too)
            let across = on.into_iter().find(|f| *f != wall);
            crease = across.map(|f| (f, e)).or(crease);
        }
    }
    let Some((front, foot)) = front else {
        return Ok(None);
    };
    let mut normal = |f| outward(body, f, vertex.point(), budget, cx);
    let (Some(up), Some(facing), flat) = (normal(over)?, normal(side)?, normal(front)?) else {
        return Ok(None);
    };
    let at = vertex.point();
    // along one of the two faces, away from the other's outer side
    let away = |own: Vec3, other: Vec3| {
        let w = (own * other.dot(own) - other).normalized();
        w.map(Vec3::from)
    };
    let back = leaving(body, pick, v).and_then(Vec3::normalized);
    let (Some(back), Some(into), Some(down)) = (back, away(up, facing), away(facing, up)) else {
        return Ok(None);
    };
    let Some((across, crease)) = crease.filter(|_| front != wall) else {
        return Ok(None);
    };
    let far = crease.ends().into_iter().find(|w| *w != v);
    let far = far.and_then(|w| body.vertex(w)).map(|w| w.point() - at);
    let (EdgeShape::Curve { curve, interval }, Some(far)) = (crease.shape(), far) else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || pay(budget, cx.stop))?;
    // a cone that narrows upwards leaves the front's plane again, and the crease comes down in front of the plate: by its
    // way from the end. Beside one that widens it may dip first, and is read by where it ends
    let rise = match cone {
        Some((widens, _)) if widens.dot(up) < 0.0 => leaving(body, crease.id(), v)
            .and_then(Vec3::normalized)
            .map(|w| Vec3::from(w) * reach),
        _ => Some(far),
    };
    let Some(rise) = rise.filter(|w| across == front && w.dot(up) > tol) else {
        return Ok(None);
    };
    let ahead = rise.dot(facing);
    let (mut crossed, mut both, mut ended) = (0.0, false, None);
    let stands = match (cone, line) {
        (None, Some(_)) if ahead.abs() <= tol => Stands::Before,
        (None, Some(_)) if !runs => return Ok(None),
        (None, Some(_)) => {
            let way = |e| leaving(body, e, v).and_then(Vec3::normalized);
            let wall = outward(body, wall, at, budget, cx)?;
            let (Some(along), Some(down_front), Some(flat), Some(wall)) =
                (way(stood), way(foot), flat, wall)
            else {
                return Ok(None);
            };
            let far = [into, down].map(|w| w * reach);
            // in a corner that is not convex the post is not what lies behind both
            if Vec3::from(along).dot(flat) >= 0.0
                || one_holds([wall, flat], (Vec3::from(back) * -1.0, far), tol)
            {
                return Ok(None);
            }
            crossed = crossed_to([wall, flat], (Vec3::from(back) * -1.0, far));
            // where the corner stands off a wall, the blend's own end may not reach both: the two then meet the pick's line
            // apart, by half as much as a corner put between them stands off each
            let on = Vec3::from(back) * -1.0;
            let meets = |e, n: Vec3| {
                let far = ends(body, e).into_iter().flatten().find(|w| *w != v);
                let far = far.and_then(|w| body.vertex(w));
                far.map(|w| (w.point() - at).dot(n) / n.dot(on))
            };
            ended = Some(far.map(|p| at + p + on * crossed_to([wall, flat], (on, [p, p]))));
            let apart = meets(stood, wall).zip(meets(foot, flat));
            // (each edge at the vertex is paid for above)
            both = vertex.edges().count() == 4
                && apart.is_some_and(|(a, b)| (a - b).abs() <= ON_BOTH * tol)
                && crate::free_cap::cut_by_both(
                    body,
                    [pick, stood, foot, crease.id()],
                    ([wall, flat], [along, down_front].map(Vec3::from)),
                    on,
                );
            Stands::Under(flat)
        }
        (None, None) => return Ok(None),
        (Some((widens, inside)), _) => {
            let along = leaving(body, stood, v).and_then(Vec3::normalized);
            let (Some(along), Some(flat)) = (along, flat) else {
                return Ok(None);
            };
            let lean = [widens.cross(up).length(), flat.dot(up), facing.dot(up)];
            if !inside || lean.iter().any(|l| l.abs() > SQUARE) {
                return Ok(None);
            }
            beside_cone(flat, (Vec3::from(along), ahead))
        }
    };
    // one wall in two faces is followed as one ([`super::standing`])
    let two = BTreeSet::from([wall, front]);
    let read = crate::keep_features::read_walls(body, &two, budget, cx)?;
    if let [a, b] = read.as_slice()
        && crate::keep_features::one_wall(body, a, b)
    {
        return Ok(None);
    }
    let on_line = on_line(body, pick, at, tol, budget, cx)?;
    let straight = on_line.is_some();
    let others = ends(body, pick).into_iter().flatten();
    let others = others.filter_map(|w| body.vertex(w));
    let length = others.map(|w| (w.point() - at).length());
    Ok(Some(Place {
        vertex: v,
        pick,
        at,
        on_line: on_line.unwrap_or(at),
        straight,
        on: Vec3::from(back) * -1.0,
        length: length.fold(0.0_f64, f64::max),
        up,
        out: facing,
        into,
        down,
        reach,
        height: rise.dot(up),
        column: i,
        side,
        front,
        foot,
        stood,
        stands,
        crossed,
        ended,
        both,
    }))
}

/// An end beside a post that the blend is to run on into: the pick, the wall's foot there, the face it stands on, and what
/// stands there.
pub(crate) type Widening = (EdgeId, EdgeId, FaceId, Beside);

/// What stands at the end of a pick ([`beside_widening`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Beside {
    /// Walls that the blend runs on into.
    Walls,
    /// A cone stored as a net, whose edges are not carried on.
    ConeNet,
    /// Walls that the blend runs on into, in one request with an end that holds one wall's plane: not built, whatever the order.
    Held,
    /// Two flat walls, a net proved to be a plane among them or the pick's faces: on those planes the end is read and blended
    /// as between planes, so that a spline copy gives the same.
    FlatNets,
}

/// Whether the pick `(edge, reach)` ends at the foot `g` of a flat wall over `over` that the blend is to run on into: a
/// convex corner of two flat walls, neither of which holds alone ([`Stands::Under`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn at_corner(
    body: &Brep,
    (over, g): (FaceId, EdgeId),
    (edge, reach, opts): (EdgeId, f64, &BlendOptions),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<VertexId>, InsertError> {
    for v in ends(body, edge).into_iter().flatten() {
        pay(budget, cx.stop)?;
        if !ends(body, g).is_some_and(|vs| vs.contains(&v)) {
            continue;
        }
        let end = (edge, v, reach, runs_on(opts, (edge, v)));
        let place = place(body, (0, (over, &[g], None)), end, budget, cx)?;
        if place.is_some_and(|p| matches!(p.stands, Stands::Under(_))) {
            return Ok(Some(v));
        }
    }
    Ok(None)
}

/// Whether the blends of the picks `each` run on, by `runs`, at every corner of two flat walls that they end at.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn all_met(
    body: &Brep,
    (each, reaches, opts): (&[Pick], &[f64], &BlendOptions),
    runs: &[Past],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for (p, &reach) in each.iter().zip(reaches) {
        let sides = faces_of(body, p.edge);
        for v in ends(body, p.edge).into_iter().flatten() {
            for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                pay(budget, cx.stop)?;
                let g = e.id();
                let on = faces_of(body, g);
                let over = on.iter().find(|f| sides.contains(f));
                let Some(&over) = over.filter(|_| g != p.edge) else {
                    continue;
                };
                if let Some(at) = at_corner(body, (over, g), (p.edge, reach, opts), budget, cx)? {
                    for _ in runs {
                        pay(budget, cx.stop)?;
                    }
                    if !runs.iter().any(|r| r.vertex == at) {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

/// The first end of a pick of `asks`, by the edge and the end, where the wall over one of its faces is a cone that widens
/// or narrows upwards, or one of two flat walls that lean, and the blend is to run on into it: with the wall's foot there,
/// that face, and whether it is a cone stored as a net. `tol` or less of growth over the blend's reach is none.
///
/// Two flat walls with a net among them or the pick's faces are said as that ([`Beside::FlatNets`]), before any other end, and read
/// again on their planes.
///
/// No other route builds such an end: the plane of the front that meets the cone there, carried on, keeps a fin. But where
/// two flat walls both cut the blend's own end ([`crate::free_cap::cut_by_both`]) it is right by itself, but at a post so thin that
/// the two meet past its far side, and does not ask. And two flat walls are such an end only where the blend is asked to run on
/// there ([`runs_on`]): every other style stops at the edge's end, on the squarer wall's plane.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn beside_widening(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Widening>, InsertError> {
    let paid = |_| pay(budget, cx.stop);
    let Some(each) = super::picks_by(asks, paid)? else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let mut first: Option<Widening> = None;
    let mut nets: Option<Widening> = None;
    let (mut flat, mut held) = (false, false);
    for p in &each {
        for v in ends(body, p.edge).into_iter().flatten() {
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let sides = faces_of(body, p.edge);
            for g in vertex
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|g| *g != p.edge)
            {
                pay(budget, cx.stop)?;
                let on = faces_of(body, g);
                let Some(&over) = on.iter().find(|f| sides.contains(f)) else {
                    continue;
                };
                let Some(w) = on.into_iter().find(|w| *w != over) else {
                    continue;
                };
                let Some((cone, net)) = cone_of(body, w, budget, cx)? else {
                    let runs = runs_on(opts, (p.edge, v));
                    let found = beside_flat(body, (p, v), (over, g, w), runs, budget, cx)?;
                    let Some((what, false)) = found else {
                        continue;
                    };
                    if !runs {
                        held = true;
                        continue;
                    }
                    let to = if what == Beside::FlatNets {
                        &mut nets
                    } else {
                        flat = true;
                        &mut first
                    };
                    if to.is_none_or(|x| (p.edge, g) < (x.0, x.1)) {
                        *to = Some((p.edge, g, over, what));
                    }
                    continue;
                };
                let Some(p0) = super::edge_point(body, g, 0.5) else {
                    continue;
                };
                let n = match scx_bodyq::outward_normal_near(body, w, p0, budget, cx.stop) {
                    Ok(Some(n)) => n,
                    Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
                    Ok(None) | Err(_) => continue,
                };
                // (how far the cone's face goes along its axis is read once the route is chosen: a walk of its edges)
                let Some(inside) = super::inside_cone(&cone, (p0, n)) else {
                    continue;
                };
                let widens = super::widens(&cone);
                let wall = (over, &[g][..], Some((widens, inside)));
                let Some(at) = place(body, (0, wall), (p.edge, v, p.reach, false), budget, cx)?
                else {
                    continue;
                };
                if !straight(body, p.edge, tol, budget, cx)? {
                    continue;
                }
                let growth = cone.slope().abs() * widens.dot(at.up) * p.reach;
                // a net's edges are not carried on: beside one that narrows the blend's own corner decides, as for any
                // other wall
                let reads = growth > tol || (growth < -tol && !net);
                let ends_it = matches!(at.stands, Stands::Over | Stands::Under(_));
                if reads
                    && ends_it
                    && super::concave_edge(body, p.edge, p.reach, budget, cx)? == Some(false)
                    && first.is_none_or(|x| (p.edge, g) < (x.0, x.1))
                {
                    let what = if net { Beside::ConeNet } else { Beside::Walls };
                    first = Some((p.edge, g, over, what));
                }
            }
        }
    }
    // the route runs on at every such end of the request, so beside one that holds a wall it would say nothing of that
    if let Some(at) = first.as_mut().filter(|_| flat && held) {
        at.3 = Beside::Held;
    }
    Ok(nets.or(first))
}

/// What the end `v` of the pick is at the flat wall `w` over `over`, with its foot `g`, for a blend that runs on there
/// ([`Beside::Walls`], or [`Beside::FlatNets`] where `nets` are asked about), and whether the blend's own end, cut by both, runs on
/// there already; `None` where that is no corner of two walls.
///
/// # Errors
///
/// A spent budget or a stop.
fn beside_flat(
    body: &Brep,
    (p, v): (&Pick, VertexId),
    (over, g, w): (FaceId, EdgeId, FaceId),
    nets: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Beside, bool)>, InsertError> {
    let tol = body.resolution().approx().mm();
    let what = if nets && between_nets(body, (p.edge, v), (over, g, w), budget, cx)? {
        (Beside::FlatNets, false)
    } else {
        let wall = (over, &[g][..], None);
        let at = place(body, (0, wall), (p.edge, v, p.reach, true), budget, cx)?;
        let Some(at) = at.filter(|at| matches!(at.stands, Stands::Under(_))) else {
            return Ok(None);
        };
        // (but at a post thinner than that)
        let own = at.both && !at.past_a_thin_post(body, over, budget, cx)?;
        (Beside::Walls, own)
    };
    let meets = straight(body, p.edge, tol, budget, cx)?
        && super::concave_edge(body, p.edge, p.reach, budget, cx)? == Some(false);
    Ok(meets.then_some(what))
}

/// The ends of the picks of `asks` at a corner of two flat walls, neither of which holds the blend alone: where asked to run on
/// ([`crate::EndStyle::RunOn`]) it goes into both, and by every other style it stops. Each with whether the walls read as such a
/// corner as they are: beside a net they may be one only on their planes ([`Beside::FlatNets`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13565: at each pick's end where more than three edges meet, what [`beside_widening`] reads there
pub(super) fn corners(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeMap<(EdgeId, VertexId), bool>, InsertError> {
    let mut out = BTreeMap::new();
    let paid = |_| pay(budget, cx.stop);
    let Some(each) = super::picks_by(asks, paid)? else {
        return Ok(out);
    };
    for p in &each {
        for v in ends(body, p.edge).into_iter().flatten() {
            let mut edges = Vec::new();
            for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                pay(budget, cx.stop)?;
                edges.push(e.id());
            }
            if edges.len() < 4 {
                continue;
            }
            let sides = faces_of(body, p.edge);
            for g in edges.into_iter().filter(|g| *g != p.edge) {
                let on = faces_of(body, g);
                let Some(&over) = on.iter().find(|f| sides.contains(f)) else {
                    continue;
                };
                let Some(w) = on.into_iter().find(|w| *w != over) else {
                    continue;
                };
                if cone_of(body, w, budget, cx)?.is_some() {
                    continue;
                }
                let at = (over, g, w);
                let Some((what, _)) = beside_flat(body, (p, v), at, true, budget, cx)? else {
                    continue;
                };
                let sure = what != Beside::FlatNets
                    || beside_flat(body, (p, v), at, false, budget, cx)?.is_some();
                out.insert((p.edge, v), sure);
                break;
            }
        }
    }
    Ok(out)
}

/// Whether the end `v` of `pick` is at flat walls that face it, `w` over `over` with the foot `g` and a front, another face, over the
/// pick's other one: every face there is a plane or a net proved to be one, and one is a net. Other walls may
/// stand between the two; they may be the two parts of one plane, where a third wall leans through its foot.
// perf: PF13565: at a pick's end beside two walls, one a net or standing on one: each face there is proved a plane
fn between_nets(
    body: &Brep,
    (pick, v): (EdgeId, VertexId),
    (over, g, w): (FaceId, EdgeId, FaceId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let side = faces_of(body, pick).into_iter().find(|f| *f != over);
    let (Some(side), Some(vertex)) = (side, body.vertex(v)) else {
        return Ok(false);
    };
    let (mut front, mut crease) = (None, false);
    let mut faces = BTreeSet::new();
    for e in vertex.edges().map(scx_brep::Edge::id) {
        pay(budget, cx.stop)?;
        let on = faces_of(body, e);
        faces.extend(on.iter().copied());
        if e == pick || e == g {
            continue;
        }
        if on.contains(&side) {
            front = on.into_iter().find(|f| *f != side);
        } else {
            crease |= on.contains(&w);
        }
    }
    let Some(front) = front.filter(|f| crease && *f != w) else {
        return Ok(false);
    };
    let net = |f: &FaceId| {
        let s = body.face(*f).map(scx_brep::Face::surface);
        matches!(s, Some(Surface::Nurbs(_)))
    };
    let back = leaving(body, pick, v).and_then(Vec3::normalized);
    let (true, Some(back)) = (faces.iter().any(net), back) else {
        return Ok(false);
    };
    for f in faces {
        let Some(n) = outward(body, f, vertex.point(), budget, cx)? else {
            return Ok(false);
        };
        if (f == w || f == front) && n.dot(Vec3::from(back)) <= 0.0 {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The cone the face `w` is, and whether it is stored as a net proved to be one.
fn cone_of(
    body: &Brep,
    w: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(scx_surface::Cone, bool)>, InsertError> {
    match body.face(w).map(scx_brep::Face::surface) {
        Some(Surface::Cone(c)) => Ok(Some((*c, false))),
        Some(Surface::Nurbs(_)) => {
            let found = crate::flat::cone_named(body, w, budget, cx)?;
            Ok(found.map(|c| (c, true)))
        }
        _ => Ok(None),
    }
}

/// The outward normal of the face `f` where it is a plane, a net proved to be one included, at its point nearest `p`.
fn outward(
    body: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    if let Ok(plane) = scx_bodyq::outward_plane(body, f) {
        return Ok(Some(plane.outward));
    }
    let Some(plane) = crate::flat::Flats::default().plane(body, f, 0, budget, cx)? else {
        return Ok(None);
    };
    match scx_bodyq::outward_normal_near(body, f, p, budget, cx.stop) {
        Ok(n) => Ok(n.map(|n| *plane.frame().z() * n.dot(*plane.frame().z()).signum())),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// How an upright flat front of outward normal `front` stands beside the cone that the post is over `A`, their crease
/// leaning `ahead` of the plate's side; `along` is the way the cone's foot leaves the pick's end.
///
/// Where the cone goes on inside the front's plane and the crease leans out, the corner of the two is convex and comes
/// in under `A`. Everywhere else the cone alone is the post: whether the front goes on behind the plate's side the
/// body does not say.
fn beside_cone(front: Vec3, (along, ahead): (Vec3, f64)) -> Stands {
    if ahead < 0.0 || along.dot(front) > 0.0 {
        Stands::Over
    } else {
        Stands::Under(front)
    }
}

/// Whether a blend is asked to run on past the end `at` ([`crate::EndStyle::RunOn`]). Any other style stops at the corner of two flat
/// walls: on the squarer one's plane, or cut by both where the blend's own end is (rows `PF922`, `PF7168`).
fn runs_on(opts: &BlendOptions, (edge, v): (EdgeId, VertexId)) -> bool {
    opts.style_at(edge, v) == crate::EndStyle::RunOn
}

/// The point of the straight edge `e`'s line nearest `p`, a vertex of it; `None` where the edge is curved.
fn on_line(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point3>, InsertError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || pay(budget, cx.stop))?;
    Ok(line.map(|(o, d)| o + d * (p - o).dot(d)))
}

/// Whether one of two flat walls through a pick's end, of outward normals `walls`, holds alone over the blend's section,
/// to `tol` along the pick's way `on` past that end. `far` are the section's far corners from there.
fn one_holds(walls: [Vec3; 2], (on, far): (Vec3, [Vec3; 2]), tol: f64) -> bool {
    let [w, f] = walls;
    let (a, b) = (w.dot(on), f.dot(on));
    // a wall that does not face the pick bounds the post's other side: the one that does ends the blend alone where the
    // whole section on its plane is behind that other
    let alone = |(w, a): (Vec3, f64), (f, b): (Vec3, f64)| {
        far.iter().all(|p| f.dot(*p) - b * (w.dot(*p) / a) <= tol)
    };
    match (a < 0.0, b < 0.0) {
        (false, false) => return false,
        (true, false) => return alone((w, a), (f, b)),
        (false, true) => return alone((f, b), (w, a)),
        (true, true) => {}
    }
    // how much farther along the pick the front goes than the wall, at each far corner
    let past = far.map(|p| w.dot(p) / a - f.dot(p) / b);
    past.iter().all(|d| *d >= -tol) || past.iter().all(|d| *d <= tol)
}

/// Whether one of the flat faces `of`, those of a pick whose cut the box `band` holds, lies in the plane of the face that `column`
/// stands on, outward as that is: then the cut keeps to that plane's inner side.
pub(super) fn in_plane_of(
    body: &Brep,
    column: &WallColumn,
    (of, band): (&[FaceId], &Boxed),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(size) = band.extent().map(|b| (b.max() - b.min()).length()) else {
        return Ok(false);
    };
    let (o, z) = (column.frame.origin(), Vec3::from(column.frame.z()));
    for &f in of {
        pay(budget, cx.stop)?;
        let p = (body.face(f).into_iter().flat_map(scx_brep::Face::uses))
            .find_map(|u| body.vertex(u.edge().ends()[0]).map(scx_brep::Vertex::point));
        let Some(p) = p else {
            continue;
        };
        let Some(n) = outward(body, f, p, budget, cx)? else {
            continue;
        };
        let far = size + (p - o).length();
        if (p - o).dot(z).abs() + (n - z).length() * far <= column.tolerance {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How far along `on` past a pick's end flat walls of outward normals `walls` still cross the section with the far corners
/// `far`; infinite where one does not face the pick.
fn crossed_to(walls: [Vec3; 2], (on, far): (Vec3, [Vec3; 2])) -> f64 {
    let of = |w: Vec3| {
        let a = -w.dot(on);
        far.map(|p| if a > 0.0 { w.dot(p) / a } else { f64::INFINITY })
    };
    walls.into_iter().flat_map(of).fold(0.0_f64, f64::max)
}

/// What a step is paid from: what is left of the blend's grant, every step of this module on the one balance.
type Paid<'a, 'b, 'c> = (&'a mut Budget, &'b mut Cx<'c>);

/// `make` on what is left, a step that notes its own work.
fn on_left<T>(
    (left, cx): Paid<'_, '_, '_>,
    make: impl FnOnce(&mut Cx<'_>) -> Result<Option<T>, InsertError>,
) -> Result<Option<T>, InsertError> {
    on_balance(left, cx, make, |_| 0)?
}

/// The prism on `outline` ([`crate::past_opening::prism`]).
fn block(
    frame: &Frame,
    outline: Vec<Segment>,
    span: [f64; 2],
    paid: Paid<'_, '_, '_>,
) -> Result<Option<Brep>, InsertError> {
    on_left(paid, |cx| prism(frame, outline, Vec::new(), span, cx))
}

/// `a` with `b` by `how` ([`crate::past_opening::op`]).
pub(super) fn op(
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<Done<NoItems>>, InsertError> {
    let work = |made: &Result<Option<Done<NoItems>>, InsertError>| {
        let made = made.as_ref().ok().and_then(Option::as_ref);
        made.map_or(0, |d| d.report.work)
    };
    on_balance(left, cx, |cx| crate::past_opening::op(a, b, how, cx), work)?
}

/// Whether `solid` holds nothing past `less`; `None` where the Boolean gives nothing.
fn within(solid: &Brep, less: &Brep, paid: Paid<'_, '_, '_>) -> Result<Option<bool>, InsertError> {
    let gone = op(solid, less, BooleanOp::Subtract, paid)?;
    Ok(gone.map(|d| d.body.faces().len() == 0))
}

/// Whether `F` carried on, as `asked` for (`planned`: by a column of its own), keeps nothing of the plate out of `W`'s column `above`: read on
/// the triangle that holds the blend's section. `false` where that is not told.
fn keeps_nothing(
    body: &Brep,
    place: &Place,
    planned: bool,
    above: &Brep,
    asked: Option<SurfaceExtension>,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<bool, InsertError> {
    let span = [-place.length, REACH * place.reach];
    let Some(all) = place.sections(span, (&mut *left, &mut *cx))? else {
        return Ok(false);
    };
    let flat = scx_bodyq::outward_plane(body, place.front).ok();
    let round = RoundWall::of(body, place.front, place.out);
    let held = match (flat, round) {
        (Some(plane), _) => behind(place, &all, plane.outward, (&mut *left, &mut *cx))?,
        (None, Some(round)) => {
            let Some(inward) = round.inward(place.at) else {
                return Ok(false);
            };
            // (a planned column carries the round wall on as itself)
            if planned || asked != Some(SurfaceExtension::Tangent) {
                on_left((&mut *left, &mut *cx), |cx| round.cut(&all, cx))?
            } else {
                behind(place, &all, inward * -1.0, (&mut *left, &mut *cx))?
            }
        }
        _ => None,
    };
    match held {
        None => Ok(false),
        Some(held) if held.faces().len() == 0 => Ok(true),
        Some(held) => Ok(within(&held, above, (left, cx))? == Some(true)),
    }
}

/// What of `solid` lies behind the plane through the place's end of outward normal `out`.
fn behind(
    place: &Place,
    solid: &Brep,
    out: Vec3,
    paid: Paid<'_, '_, '_>,
) -> Result<Option<Brep>, InsertError> {
    behind_plane(place.reach, solid, (place.at, out), paid)
}

/// What of `solid` lies behind the plane through `at` of outward normal `out`; `reach` is the blend's.
fn behind_plane(
    reach: f64,
    solid: &Brep,
    (at, out): (Point3, Vec3),
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(corners) = solid.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let far = corners.iter().map(|c| (*c - at).length());
    let w = 2.0 * far.fold(reach, f64::max);
    let Some(frame) = frame_square_to(at, out * -1.0) else {
        return Ok(None);
    };
    let square = [(-w, -w), (w, -w), (w, w), (-w, w)].map(|(x, y)| Point2::new(x, y));
    let half = block(
        &frame,
        super::outline_of(&square),
        [0.0, w],
        (&mut *left, &mut *cx),
    )?;
    let Some(half) = half else {
        return Ok(None);
    };
    Ok(op(solid, &half, BooleanOp::Intersect, (left, cx))?.map(|d| d.body))
}

/// An end as [`into_walls`] decides it.
struct Decided {
    /// `W`'s column, carried on through the face.
    above: Brep,
    /// `F`'s columns, by place.
    fronts: Vec<usize>,
    /// Whether a column on any face has `F`'s foot.
    planned: bool,
    /// How far past the end the blend can run on.
    length: Option<f64>,
    /// What is taken away before the pick's side, where it can and no other pick's cut lies in it.
    front: Option<Brep>,
}

/// Sets what is taken away at each of the ends `read` ([`Place::taken_away`]). Where that meets another pick's cut at a corner of two
/// flat walls or of a wall and a front ([`Stands::Under`]), all such ends are read again from the next of their lengths
/// on, together: so the order of the picks says nothing.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
// perf: PF13565: only where two picks' blends come near each other at such ends: up to two more readings of their lengths
fn take_fronts(
    body: &Brep,
    columns: &[WallColumn],
    (each, cuts): (&[Pick], &[Cut]),
    (read, all): (&[Place], &mut [Decided]),
    (left, cx): Paid<'_, '_, '_>,
) -> Result<(), InsertError> {
    let under = |p: &Place| matches!(p.stands, Stands::Under(_));
    for from in 0..LENGTHS.len() {
        if from > 0 {
            for (place, end) in read.iter().zip(&mut *all).filter(|(p, _)| under(p)) {
                let Some(column) = columns.get(place.column) else {
                    continue;
                };
                let of = (column, &end.above);
                end.length = run_on(body, (place, from), of, (&mut *left, &mut *cx))?;
            }
        }
        pay_all(read.len(), left, cx)?;
        // (an end of these that does not run on ends the route)
        let ran: Vec<(&Place, f64)> = (read.iter().zip(&*all))
            .filter(|(p, _)| under(p))
            .filter_map(|(p, d)| Some((p, d.length?)))
            .collect();
        let mut fronts = Vec::with_capacity(read.len());
        for (place, end) in read.iter().zip(&*all) {
            let front = match (end.length, columns.get(place.column)) {
                (Some(to), Some(column)) => {
                    let of = (each, cuts, &ran[..]);
                    place.taken_away(body, to, column, of, (&mut *left, &mut *cx))?
                }
                _ => None,
            };
            fronts.push(front);
        }
        // one of the two readings of an end is enough
        let mut again = false;
        for (place, _) in read
            .iter()
            .zip(&fronts)
            .filter(|(p, f)| under(p) && f.is_none())
        {
            pay_all(read.len(), left, cx)?;
            let mut twins = read.iter().zip(&fronts).filter(|(q, _)| q.is_twin(place));
            again |= !twins.any(|(_, f)| f.is_some());
        }
        for (end, front) in all.iter_mut().zip(fronts) {
            end.front = front;
        }
        if !again {
            break;
        }
    }
    Ok(())
}

/// The ends as read, each corner of two flat walls once: a reading of it that runs on before one that does not, and of two that
/// do the one over the face that more of the ends are read over, then over the first face: so the ends at one post, whose walls may
/// stand in several columns, are read alike, whatever the order of the columns and the picks.
///
/// # Errors
///
/// A spent budget or a stop.
fn one_of_twins(
    columns: &[WallColumn],
    found: Vec<Place>,
    decided: Vec<Decided>,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<(Vec<Place>, Vec<Decided>), InsertError> {
    pay_all(found.len(), left, cx)?;
    let over = |p: &Place| columns.get(p.column).map(|c| c.face);
    let mut ends: BTreeMap<Option<FaceId>, usize> = BTreeMap::new();
    for (place, end) in found.iter().zip(&decided) {
        if matches!(place.stands, Stands::Under(_)) && end.front.is_some() {
            *ends.entry(over(place)).or_default() += 1;
        }
    }
    let rank = |place: &Place, end: &Decided| {
        let face = over(place);
        let most = ends.get(&face).copied().unwrap_or_default();
        (end.front.is_none(), core::cmp::Reverse(most), face)
    };
    let mut read: Vec<Place> = Vec::with_capacity(found.len());
    let mut all: Vec<Decided> = Vec::with_capacity(found.len());
    for (place, end) in found.into_iter().zip(decided) {
        pay_all(1 + read.len(), left, cx)?;
        let twin = read.iter().position(|q| q.is_twin(&place));
        match twin.map(|i| (read.get_mut(i), all.get_mut(i))) {
            None => {
                read.push(place);
                all.push(end);
            }
            Some((Some(q), Some(d))) if rank(&place, &end) < rank(q, d) => {
                (*q, *d) = (place, end);
            }
            Some(_) => {}
        }
    }
    Ok((read, all))
}

/// Sets what is given back of a column that several blends run on into, each at a corner of its own ([`Stands::Under`]): what lies
/// behind the front of each, for it is given back once. `false` where that would leave out some of what one of the blends
/// takes of the post there: its corner is not the whole of what bounds the post beside another.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
// perf: PF13565: only where the blends of two picks run on into one wall's column: two Booleans for each such end to put the column
// together, and two to see that each end keeps its own
fn one_post(
    read: &[Place],
    all: &mut [Decided],
    (left, cx): Paid<'_, '_, '_>,
) -> Result<bool, InsertError> {
    pay_all(read.len(), left, cx)?;
    let mut posts: BTreeMap<usize, Vec<(usize, &Place, Vec3)>> = BTreeMap::new();
    for (i, (place, end)) in read.iter().zip(&*all).enumerate() {
        if let (Stands::Under(out), true) = (place.stands, end.front.is_some()) {
            let of = posts.entry(place.column).or_default();
            of.push((i, place, out));
        }
    }
    for ends in posts.into_values().filter(|e| e.len() > 1) {
        let mut whole: Option<Brep> = None;
        for (i, place, out) in &ends {
            whole = match whole {
                None => all.get(*i).map(|d| d.above.clone()),
                Some(w) => behind(place, &w, *out, (&mut *left, &mut *cx))?,
            };
            if whole.is_none() {
                return Ok(false);
            }
        }
        let Some(whole) = whole else {
            return Ok(false);
        };
        for (i, place, _) in &ends {
            let Some(end) = all.get_mut(*i) else {
                return Ok(false);
            };
            let Some(to) = end.length else {
                return Ok(false);
            };
            let span = [-place.length, to];
            let Some(cut) = place.sections(span, (&mut *left, &mut *cx))? else {
                return Ok(false);
            };
            let own = op(
                &cut,
                &end.above,
                BooleanOp::Intersect,
                (&mut *left, &mut *cx),
            )?;
            let Some(own) = own.map(|d| d.body) else {
                return Ok(false);
            };
            if own.faces().len() > 0 && within(&own, &whole, (&mut *left, &mut *cx))? != Some(true)
            {
                return Ok(false);
            }
            end.above = whole.clone();
        }
    }
    Ok(true)
}

/// Where the blends of the picks `each` run on into a wall at their end (module docs). `cuts` are what each
/// can take, and `alone` is unset where some picks are blended
/// already. Every step is paid from what is left.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn into_walls(
    body: &Brep,
    columns: &[WallColumn],
    (each, reaches, cuts): (&[Pick], &[f64], &[Cut]),
    opts: &BlendOptions,
    alone: bool,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Into, InsertError> {
    let (every, listed) = (opts.surface_extension, &opts.edge_extensions[..]);
    let found = noted(left, cx, |left, cx| {
        places(body, columns, (each, reaches, opts), left, cx)
    })?;
    let mut read: Vec<Place> = Vec::with_capacity(found.len());
    let mut all: Vec<Decided> = Vec::with_capacity(found.len());
    // a corner of two flat walls is read from either face of the pick, and is one end: the first that runs on stands.
    // Beside other picks both are read, for what the one would take away may hold another's cut
    let single = each.len() == 1;
    for place in found {
        pay_all(1 + read.len(), left, cx)?;
        let mut twins = read.iter().zip(&all).filter(|(q, _)| q.is_twin(&place));
        if single && twins.any(|(_, d)| d.length.is_some()) {
            continue;
        }
        let Some(column) = columns.get(place.column) else {
            return Ok(Into::Untold);
        };
        let mut above = on_left((&mut *left, &mut *cx), |cx| column_above(column, cx))?;
        if let (Some(whole), Stands::Under(out)) = (&above, place.stands) {
            let mut post = behind(&place, whole, out, (&mut *left, &mut *cx))?;
            // a thin post ends on its far side's walls too: past them the blend would cut the plate again
            let far = noted(left, cx, |left, cx| {
                place.far_walls(body, column.face, left, cx)
            })?;
            for wall in far {
                post = match post {
                    Some(p) => behind_plane(place.reach, &p, wall, (&mut *left, &mut *cx))?,
                    None => None,
                };
            }
            above = post;
        }
        let Some(above) = above else {
            return Ok(Into::Untold);
        };
        let (mut fronts, mut planned) = (Vec::new(), false);
        for (i, c) in columns.iter().enumerate() {
            pay_all(1 + c.feet.len(), left, cx)?;
            if c.feet.contains(&place.foot) {
                planned = true;
                if c.face == place.side {
                    fronts.push(i);
                }
            }
        }
        let length = if alone {
            run_on(body, (&place, 0), (column, &above), (&mut *left, &mut *cx))?
        } else {
            None
        };
        read.push(place);
        all.push(Decided {
            above,
            fronts,
            planned,
            length,
            front: None,
        });
    }
    take_fronts(
        body,
        columns,
        (each, cuts),
        (&read, &mut all),
        (&mut *left, &mut *cx),
    )?;
    let (read, mut all) = one_of_twins(columns, read, all, (&mut *left, &mut *cx))?;
    // an end runs on only with every other end that its front's columns have, and every pick's at its vertex
    loop {
        let mut stay = None;
        for (i, (place, end)) in read.iter().zip(&all).enumerate() {
            if end.front.is_some()
                && !free(
                    body,
                    columns,
                    each,
                    (&read[..], &all[..], place, end),
                    left,
                    cx,
                )?
            {
                stay = Some(i);
                break;
            }
        }
        let Some(end) = stay.and_then(|i| all.get_mut(i)) else {
            break;
        };
        end.front = None;
    }
    if !one_post(&read, &mut all, (&mut *left, &mut *cx))? {
        return Ok(Into::Untold);
    }
    let mut runs: Vec<Past> = Vec::new();
    let mut out = BTreeSet::new();
    for (place, end) in read.iter().zip(all) {
        if let Some(front) = end.front {
            let own = matches!(place.stands, Stands::Under(_));
            runs.push(Past {
                vertex: place.vertex,
                foot: place.stood,
                above: own.then_some(end.above),
                front,
                pick: place.pick,
                cut_end: end.length.and_then(|to| place.cut_end(to)),
            });
            out.extend(end.fronts);
            continue;
        }
        let Some(column) = columns.get(place.column) else {
            return Ok(Into::Untold);
        };
        // the walls' columns are not the post there
        if matches!(place.stands, Stands::Under(_)) {
            return Ok(Into::Untold);
        }
        // the column itself would keep plate beside the pick that no post stands on
        if upright(column) && !place.covered(body, column, 0.0, (&mut *left, &mut *cx))? {
            return Ok(Into::Untold);
        }
        let asked = noted(left, cx, |left, cx| {
            let (e, v) = (place.pick, place.vertex);
            extension_at_by(every, listed, e, v, || pay(left, cx.stop))
        })?;
        let paid = (&mut *left, &mut *cx);
        if !keeps_nothing(body, place, end.planned, &end.above, asked, paid)? {
            return Ok(Into::Untold);
        }
    }
    Ok(Into::Runs(runs, out))
}

/// Whether `column` is its outline carried straight down.
fn upright(column: &WallColumn) -> bool {
    column.leaning.is_none() && column.carried.is_none()
}

/// `n` steps of a search paid before it.
fn pay_all(n: usize, left: &mut Budget, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    noted(left, cx, |left, cx| {
        for _ in 0..n {
            pay(left, cx.stop)?;
        }
        Ok(())
    })
}

/// Whether the columns of the front wall at `place` may go for the run `end`: each has the blend run on at every pick's
/// end on its face, by pick, vertex and side, and so has every pick that ends at the vertex.
fn free(
    body: &Brep,
    columns: &[WallColumn],
    each: &[Pick],
    (read, all, place, end): (&[Place], &[Decided], &Place, &Decided),
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let runs = |pick: EdgeId, v: VertexId, side: Option<FaceId>| {
        let mut here = read.iter().zip(all).filter(|(_, d)| d.front.is_some());
        here.any(|(p, _)| p.pick == pick && p.vertex == v && side.is_none_or(|f| p.side == f))
    };
    for p in each {
        pay_all(1 + read.len(), left, cx)?;
        let here = ends(body, p.edge).is_some_and(|vs| vs.contains(&place.vertex));
        if here && !runs(p.edge, place.vertex, None) {
            return Ok(false);
        }
    }
    for i in &end.fronts {
        for e in columns.get(*i).into_iter().flat_map(|c| &c.ends) {
            pay_all(1 + read.len(), left, cx)?;
            if !end_vertex(body, e).is_some_and(|v| runs(e.pick, v, Some(place.side))) {
                return Ok(false);
            }
        }
        // an end with this front that keeps its columns
        pay_all(read.len(), left, cx)?;
        let mut kept = read.iter().zip(all).filter(|(_, d)| d.front.is_none());
        if kept.any(|(_, d)| d.fronts.contains(i)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The box `band` of a pick's cut that ends at the point `end` of the pick's line, the pick running on along `on` there ([`Place::cut_end`]).
fn ends_at(mut band: Boxed, (end, on): (Point3, Vec3)) -> Boxed {
    let z = Vec3::from(band.frame.z());
    let way = on.dot(z);
    if 1.0 - way.abs() > f64::EPSILON.sqrt() {
        return band;
    }
    let end = (end - band.frame.origin()).dot(z);
    if way > 0.0 {
        band.hi.z = band.hi.z.min(end);
    } else {
        band.lo.z = band.lo.z.max(end);
    }
    band
}

/// How far past `place` the blend runs on into the wall of the column, `above` as carried on through the face: the first of its lengths that
/// holds, the first `from` of them left out.
fn run_on(
    body: &Brep,
    (place, from): (&Place, usize),
    (column, above): (&WallColumn, &Brep),
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<f64>, InsertError> {
    for length in place.lengths().into_iter().skip(from) {
        let Some(tail) = place.sections(
            [0.5 * length, length + MORE * place.reach],
            (&mut *left, &mut *cx),
        )?
        else {
            return Ok(None);
        };
        if within(&tail, above, (&mut *left, &mut *cx))? == Some(true)
            && (!upright(column) || place.covered(body, column, length, (&mut *left, &mut *cx))?)
        {
            return Ok(Some(length));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use scx_boolean::boolean;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Sense;
    use scx_num::units::Length;

    use super::super::{EndWall, tests::paid};
    use super::*;

    const V: Point2 = Point2::new(2.791_502_622_129_181, 0.0);

    /// A plate to `x` = 5.2, `y` 0 to 12, `z` 0 to 30, joined with a post 40 high: round about (-2.5, 6)
    /// over the plate, with a flat front along `way` up to the plate's side.
    fn post(way: [f64; 2]) -> Brep {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let region = |ring: Vec<Segment>| Region::new(ring, Vec::new(), doc.resolution()).unwrap();
        let mut up = |ring, h: f64| {
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(h));
            scx_make::extrude(&region(ring), &Frame::WORLD, span, &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let lines = |p: &[[f64; 2]]| -> Vec<Segment> {
            let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
            (0..p.len())
                .map(|i| Segment::line(at(i), at(i + 1)))
                .collect()
        };
        let plate = up(
            lines(&[[-2.5, 0.0], [5.2, 0.0], [5.2, 12.0], [-2.5, 12.0]]),
            30.0,
        );
        let low = Point2::new(V.x - way[0] * 5.0 / way[1], -5.0);
        let (top, axis) = (Point2::new(-2.5, 14.0), Point2::new(-2.5, 6.0));
        let (far, near) = (Point2::new(-12.0, 14.0), Point2::new(-12.0, -5.0));
        let ring = vec![
            Segment::line(low, V),
            Segment::arc(axis, V, top, Sense::Forward),
            Segment::line(top, far),
            Segment::line(far, near),
            Segment::line(near, low),
        ];
        let post = up(ring, 40.0);
        boolean(&plate, &post, BooleanOp::Union, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// The pick, its end at the post, and the column of the post's foot with `more` feet that end elsewhere.
    fn asked(body: &Brep, more: usize) -> (EdgeId, VertexId, WallColumn) {
        let at = |v: VertexId| body.vertex(v).unwrap().point();
        let near = |p: Point3| move |v: &VertexId| (at(*v) - p).length() < 1e-6;
        let corner = Point3::new(V.x, V.y, 30.0);
        let vertices = || body.vertices().map(scx_brep::Vertex::id);
        let v = vertices().find(near(corner)).unwrap();
        let end = vertices().find(near(Point3::new(5.2, 0.0, 30.0))).unwrap();
        let joins = |e: EdgeId, w| ends(body, e).unwrap().contains(&w);
        let edges = || body.edges().map(scx_brep::Edge::id);
        let pick = edges().find(|e| joins(*e, v) && joins(*e, end)).unwrap();
        let faces = faces_of(body, pick);
        let up = |f: &FaceId| scx_bodyq::outward_plane(body, *f).is_ok_and(|p| p.outward.z > 0.9);
        let face = faces.into_iter().find(up).unwrap();
        let foot =
            edges().find(|e| *e != pick && joins(*e, v) && faces_of(body, *e).contains(&face));
        let mut feet = vec![edges().find(|e| !joins(*e, v)).unwrap(); more];
        feet.push(foot.unwrap());
        let column = WallColumn {
            frame: Frame::WORLD,
            outer: Vec::new(),
            holes: Vec::new(),
            below: 1.0,
            above: 1.0,
            below_outline: Vec::new(),
            tolerance: 1e-5,
            face,
            feet,
            ends: Vec::new(),
            carried: None,
            leaning: None,
            standing: Vec::new(),
        };
        (pick, v, column)
    }

    /// A plate as [`post`]'s, joined with a cone of radius 8 at the plate's top, `growth` for each mm of height, and a flat
    /// front before the plate's side; the rim of the cone at 36 in `n` pieces, every face a net where `net`. Answers
    /// the pick too.
    fn beside_a_cone(growth: f64, n: u32, net: bool) -> (Brep, EdgeId, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mm = Length::from_mm;
        let at = |x, y| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(
            &at(-2.5, 0.0),
            [mm(7.7), mm(12.0), mm(30.0)],
            &mut plain.cx(&doc),
        );
        let radii = [mm(8.0 - growth * 30.0), mm(8.0 + growth * 6.0)];
        let cone = scx_make::cone(&at(-2.5, 6.0), radii, mm(36.0), &mut plain.cx(&doc));
        let corners = [
            Point2::new(-2.311_018, -5.0),
            V,
            Point2::new(-12.0, 0.0),
            Point2::new(-12.0, -5.0),
        ];
        let ring = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
        let front = Region::new(ring.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(36.0));
        let front = scx_make::extrude(&front, &Frame::WORLD, span, &mut plain.cx(&doc));
        let mut join = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Union, &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let post = join(&cone.unwrap().body, &front.unwrap().body);
        let body = join(&plate.unwrap().body, &post);
        let is_cone = |f: &FaceId| matches!(body.face(*f).unwrap().surface(), Surface::Cone(_));
        // the longest edge of the cone at the top
        let point = |e: EdgeId, t| super::super::edge_point(&body, e, t).unwrap();
        let on_top = |e: &EdgeId| {
            (0..=4).all(|i| (point(*e, f64::from(i) / 4.0).z - 36.0).abs() < 1e-9)
                && faces_of(&body, *e).iter().any(is_cone)
        };
        let long = |e: &EdgeId| -> f64 {
            let at = |i: u32| point(*e, f64::from(i) / 8.0);
            (0..8).map(|i| (at(i + 1) - at(i)).length()).sum()
        };
        let edges = || body.edges().map(scx_brep::Edge::id);
        let rim = edges()
            .filter(on_top)
            .max_by(|a, b| long(a).total_cmp(&long(b)));
        let rim = rim.unwrap();
        let EdgeShape::Curve { interval, .. } = body.edge(rim).unwrap().shape() else {
            panic!("no curve");
        };
        let (a, b) = (interval.min(), interval.max());
        let cuts: Vec<f64> = (1..n)
            .map(|i| a + (b - a) * f64::from(i) / f64::from(n))
            .collect();
        let mut draft = body.edit();
        draft.split_edge_at(rim, &cuts).unwrap();
        let mut body = draft.finish(&doc).unwrap().0;
        if net {
            body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        let near = |v: VertexId, x: f64, y: f64| {
            let p = body.vertex(v).unwrap().point();
            (p - Point3::new(x, y, 30.0)).length() < 1e-4
        };
        let pick = body.edges().map(scx_brep::Edge::id).find(|e| {
            let [p, q] = ends(&body, *e).unwrap();
            [(p, q), (q, p)]
                .iter()
                .any(|&(p, q)| near(p, V.x, V.y) && near(q, 5.2, 0.0))
        });
        let cone = body.faces().max_by_key(|f| f.uses().count()).unwrap().id();
        let most = body.face(cone).unwrap().uses().count();
        assert!(most >= n as usize, "{most} of {n}");
        (body, pick.unwrap(), cone)
    }

    /// The round of 2 on `pick`.
    fn a_round(pick: EdgeId) -> [BlendAsk; 1] {
        [BlendAsk {
            edges: vec![pick],
            size: crate::Size::Radius(Length::from_mm(2.0)),
            section: scx_surface::blend::Section::Circle,
        }]
    }

    /// Whether a cone widens at a pick's end is told by its axis and its side alone: the pieces of its rim far from there
    /// add no step, where it widens and where it does not, and every step is paid for.
    #[test]
    fn far_pieces_of_a_cones_rim_add_nothing_to_the_reading_of_an_end() {
        for (growth, widens) in [(0.02, true), (-0.02, false)] {
            let used = [1, 32, 128].map(|n| {
                let (body, pick, _) = beside_a_cone(growth, n, false);
                let asks = a_round(pick);
                let (found, used) = paid(|budget, stop| {
                    let (doc, settings, mut scratch) =
                        (Document::default(), Settings::new(), Scratch::new());
                    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                    Ok(
                        beside_widening(&body, &asks, &BlendOptions::default(), budget, &cx)?
                            .is_some(),
                    )
                });
                assert_eq!(found, widens, "{growth} in {n}");
                used
            });
            assert_eq!(used[0], used[1], "{growth}");
            assert_eq!(used[1], used[2], "{growth}");
        }
    }

    /// A plate with a post of two flat walls over its edge's end, each `[a, l]` the plane `x` = 1 - `a` `y` + `l` (`z` - 30), and
    /// the edge.
    fn beside_two_walls(walls: [[f64; 2]; 2]) -> (Brep, EdgeId) {
        let halves = walls.map(|[a, l]| (1.0, Vec3::new(-1.0, -a, l)));
        let (body, picks) = beside_walls([-2.5, 5.2], &halves, &[3.1]);
        (body, picks[0])
    }

    /// A plate over `x`, 12 deep and 30 high, joined with a post 36 high of what lies behind flat `walls`, each by its `x` at the
    /// plate's top edge and its inward normal; and the pieces of that edge with their middles at `picks`.
    fn beside_walls(x: [f64; 2], walls: &[(f64, Vec3)], picks: &[f64]) -> (Brep, Vec<EdgeId>) {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let mut cx = plain.cx(&doc);
        let mut solid = |frame: &Frame, corners: [(f64, f64); 4], h: f64| {
            let points = corners.map(|(x, y)| Point2::new(x, y));
            let ring = super::super::outline_of(&points);
            let region = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(h));
            scx_make::extrude(&region, frame, span, &mut cx)
                .unwrap()
                .body
        };
        let plate = [(x[0], 0.0), (x[1], 0.0), (x[1], 12.0), (x[0], 12.0)];
        let plate = solid(&Frame::WORLD, plate, 30.0);
        let post = [(-30.0, -9.0), (30.0, -9.0), (30.0, 13.0), (-30.0, 13.0)];
        let mut post = solid(&Frame::WORLD, post, 36.0);
        let wide = [
            (-150.0, -150.0),
            (150.0, -150.0),
            (150.0, 150.0),
            (-150.0, 150.0),
        ];
        let behind: Vec<Brep> = (walls.iter())
            .map(|&(at, inward)| {
                let frame = frame_square_to(Point3::new(at, 0.0, 30.0), inward).unwrap();
                solid(&frame, wide, 150.0)
            })
            .collect();
        for half in &behind {
            let cut = boolean(&post, half, BooleanOp::Intersect, &mut cx);
            post = cut.unwrap().body;
        }
        let body = boolean(&plate, &post, BooleanOp::Union, &mut cx);
        let body = body.unwrap().body;
        let near = |x: f64| {
            let middle = Point3::new(x, 0.0, 30.0);
            let at = |e: &EdgeId| {
                let p = super::super::edge_point(&body, *e, 0.5);
                p.is_some_and(|p| (p - middle).length() < 1e-6)
            };
            body.edges().map(scx_brep::Edge::id).find(at).unwrap()
        };
        let picks = picks.iter().map(|x| near(*x)).collect();
        (body, picks)
    }

    /// Beside two flat walls an end asked to run on asks for the route, but not where the blend's own end is cut by both; an end
    /// that stops never does. Every reading is paid for, and a grant that is short by any amount, or a stop on
    /// the way, ends it as that.
    #[test]
    fn an_end_beside_two_walls_asks_for_the_route_where_it_needs_it() {
        use crate::EndStyle::{AsBefore, RunOn, Square};
        use scx_num::error::ErrorKind;
        // by the walls, whether the blend runs on by the route
        let posts = [
            ([[0.4, 0.0], [0.0, 0.2]], true),
            ([[0.4, 0.1], [-0.3, 0.3]], true),
            ([[0.4, 0.0], [0.0, 0.05]], false),
            ([[0.1, 0.0], [0.0, 0.3]], false),
        ];
        for (walls, runs) in posts {
            let (body, pick) = beside_two_walls(walls);
            let asks = a_round(pick);
            for ends in [AsBefore, RunOn, Square] {
                let want = ends == RunOn && runs;
                let opts = BlendOptions {
                    ends,
                    ..BlendOptions::default()
                };
                let run = |grant: Budget, stop: &Stop| {
                    let (doc, settings) = (Document::default(), Settings::new());
                    let mut scratch = Scratch::new();
                    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                    let mut budget = grant;
                    let found = beside_widening(&body, &asks, &opts, &mut budget, &cx);
                    (found.map(|f| f.is_some()), budget.used())
                };
                let (found, used) = run(Budget::unlimited(), &Stop::new());
                assert_eq!(found.unwrap(), want, "{walls:?} {ends:?}");
                let exact = run(Budget::new(used), &Stop::new()).0;
                assert_eq!(exact.unwrap(), want, "{walls:?} {ends:?}");
                for grant in 0..used {
                    let short = run(Budget::new(grant), &Stop::new()).0.unwrap_err();
                    assert_eq!(short.kind(), ErrorKind::Exhausted, "{ends:?} {grant}");
                }
                let stop = Stop::new();
                stop.set();
                let stopped = run(Budget::unlimited(), &stop).0.unwrap_err();
                assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{ends:?}");
                if want {
                    let late = |stop: &Stop| run(Budget::unlimited(), stop).0;
                    let stopped = crate::trace::stops_after(used / 2, late).unwrap_err();
                    assert_eq!(stopped.kind(), ErrorKind::Cancelled);
                }
            }
        }
    }

    /// With the walls or the plate stored as nets the end is said to be at two flat walls between nets, whatever they lean, where it is to
    /// run on, and every step to it is paid for. At one wall it is not.
    #[test]
    fn an_end_between_nets_is_told_and_paid() {
        use crate::EndStyle::{AsBefore, RunOn};
        use scx_num::error::ErrorKind;
        for walls in [
            [[0.4, 0.0], [0.0, 0.2]],
            [[1.0, 0.0], [-0.3, 0.0]],
            [[0.1, 0.0], [0.0, 0.3]],
        ] {
            let (flat, pick) = beside_two_walls(walls);
            let whole = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
            let plate = scx_bodyq::nurbs_twin_of(&flat, &faces_of(&flat, pick))
                .unwrap()
                .body;
            for body in [&whole, &plate] {
                let asks = a_round(pick);
                let opts = BlendOptions {
                    ends: RunOn,
                    ..BlendOptions::default()
                };
                let run = |grant: Budget, stop: &Stop| {
                    let (doc, settings) = (Document::default(), Settings::new());
                    let mut scratch = Scratch::new();
                    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                    let mut budget = grant;
                    let found = beside_widening(body, &asks, &opts, &mut budget, &cx);
                    (found.map(|f| f.map(|f| f.3)), budget.used())
                };
                let (found, used) = run(Budget::unlimited(), &Stop::new());
                assert_eq!(found.unwrap(), Some(Beside::FlatNets), "{walls:?}");
                let exact = run(Budget::new(used), &Stop::new()).0;
                assert_eq!(exact.unwrap(), Some(Beside::FlatNets));
                for grant in (0..16).map(|n| used * n / 16).chain([used - 1]) {
                    let short = run(Budget::new(grant), &Stop::new()).0;
                    let short = short.unwrap_err();
                    assert_eq!(short.kind(), ErrorKind::Exhausted, "{grant}: {short}");
                }
                for n in [1, used / 2] {
                    let late = |stop: &Stop| run(Budget::unlimited(), stop).0;
                    let stopped = crate::trace::stops_after(n, late);
                    let stopped = stopped.unwrap_err();
                    assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{n}: {stopped}");
                }
            }
        }
        let (flat, pick) = beside_walls([-2.5, 5.2], &[(1.0, Vec3::new(-1.0, 0.0, 0.2))], &[3.1]);
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (asks, opts) = (
            a_round(pick[0]),
            BlendOptions {
                ends: RunOn,
                ..BlendOptions::default()
            },
        );
        let found = beside_widening(&net, &asks, &opts, &mut Budget::unlimited(), &cx);
        assert_eq!(found.unwrap(), None);
        // an end between nets that stops is the blend's own
        let (flat, pick) = beside_two_walls([[0.4, 0.0], [0.0, 0.2]]);
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        let (asks, opts) = (
            a_round(pick),
            BlendOptions {
                ends: AsBefore,
                ..BlendOptions::default()
            },
        );
        let found = beside_widening(&net, &asks, &opts, &mut Budget::unlimited(), &cx);
        assert_eq!(found.unwrap(), None);
    }

    /// Two blends at a post 3 wide, run on into from both sides, and one between nets: the whole blend on a grant that is short is
    /// spent, and stopped early in any of its steps it is stopped; no refusal hides either.
    #[test]
    fn blends_at_a_thin_post_and_between_nets_spend_and_stop_as_that() {
        use scx_num::error::ErrorKind;
        let halves = [
            (1.5, Vec3::new(-1.0, -0.4, 0.0)),
            (1.5, Vec3::new(-1.0, 0.0, 0.2)),
            (-1.5, Vec3::new(1.0, -0.4, 0.1)),
            (-1.5, Vec3::new(1.0, 0.3, 0.3)),
        ];
        let (thin, both) = beside_walls([-14.0, 14.0], &halves, &[7.75, -7.75]);
        let (flat, pick) = beside_two_walls([[1.0, 0.0], [0.5, -0.017_5]]);
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        for (body, edges) in [(&thin, both), (&net, vec![pick])] {
            let size = crate::Size::Radius(Length::from_mm(1.0));
            let ask = BlendAsk {
                edges,
                size,
                ..a_round(pick)[0].clone()
            };
            let run = |grant: Option<u64>, stop: &Stop| {
                let settings = Settings::new().with_proofs(scx_num::cert::Proofs::Sample);
                let settings = grant.map_or(settings, |g| settings.with_budget(g));
                let (doc, mut scratch) = (Document::default(), Scratch::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let opts = BlendOptions {
                    ends: crate::EndStyle::RunOn,
                    ..BlendOptions::default()
                };
                let made = crate::blend_with(body, std::slice::from_ref(&ask), &opts, &mut cx);
                made.map(|m| m.done.report.work)
            };
            let work = run(None, &Stop::new()).unwrap();
            for grant in (0..24).map(|n| work * n / 48) {
                let short = run(Some(grant), &Stop::new()).unwrap_err();
                assert_eq!(
                    short.kind(),
                    ErrorKind::Exhausted,
                    "{grant} of {work}: {short}"
                );
            }
            for n in [0, 1, 16, 128] {
                let stopped = crate::trace::stops_after(n, |stop| run(None, stop)).unwrap_err();
                assert_eq!(
                    stopped.kind(),
                    ErrorKind::Cancelled,
                    "{n} of {work}: {stopped}"
                );
            }
        }
    }

    /// Of a cone stored as a net the whole boundary is read, and paid for by the use before it is: with less than
    /// that, or stopped there, the reading ends as that.
    #[test]
    fn the_boundary_of_a_cone_stored_as_a_net_is_paid_for() {
        for growth in [0.02, -0.02] {
            let used = [32_u32, 128].map(|n| {
                let run = |grant: Budget, stopped: bool| {
                    // (made anew, so that nothing of the boundary is read yet)
                    let (body, pick, _) = beside_a_cone(growth, n, true);
                    let asks = a_round(pick);
                    let (doc, settings, mut scratch, stop) = (
                        Document::default(),
                        Settings::new(),
                        Scratch::new(),
                        Stop::new(),
                    );
                    if stopped {
                        stop.set();
                    }
                    let mut budget = grant;
                    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let found =
                        beside_widening(&body, &asks, &BlendOptions::default(), &mut budget, &cx);
                    (found.map(|f| f.map(|f| f.3)), budget.used())
                };
                let (found, used) = run(Budget::unlimited(), false);
                assert_eq!(
                    found.unwrap(),
                    (growth > 0.0).then_some(Beside::ConeNet),
                    "{growth} {n}"
                );
                assert_eq!(run(Budget::new(used), false).1, used);
                for grant in [0, u64::from(n) / 2, u64::from(n), used / 2, used - 1] {
                    let short = run(Budget::new(grant), false).0;
                    assert!(
                        matches!(short, Err(InsertError::Exhausted(_))),
                        "{grant} of {used}: {short:?}"
                    );
                }
                let stopped = run(Budget::unlimited(), true).0;
                assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
                used
            });
            assert!(used[1] >= used[0] + 96, "{growth}: {used:?}");
        }
        // a stop that comes while the boundary is read is heard at the next step of it
        let (body, _, cone) = beside_a_cone(0.02, 32, true);
        let (stop, mut told) = (Stop::new(), 0);
        let mut budget = Budget::unlimited();
        let read = crate::flat::cover_paid(body.face(cone).unwrap(), |n| {
            told += 1;
            if told == 16 {
                stop.set();
            }
            crate::flat::pay(n, &mut budget, &stop)
        });
        assert!(matches!(read, Err(crate::flat::Halt::Stopped)), "{read:?}");
        assert_eq!(told, 16);
    }

    /// What an end takes is paid whole from the one grant: it runs on with what it spends, noted once, and with less it
    /// is out of it, wherever the grant ends; a stop ends it too.
    #[test]
    fn an_end_that_runs_on_keeps_to_its_grant() {
        let body = post([0.714, 0.700]);
        let (pick, v, mut column) = asked(&body, 0);
        let (axis, top) = (Point2::new(-2.5, 6.0), Point2::new(-2.5, 14.0));
        let foot = Point2::new(-12.0, 0.0);
        let far = Point2::new(-12.0, 14.0);
        column.frame = Frame::new(Point3::new(0.0, 0.0, 30.0), Vec3::Z, Vec3::X).unwrap();
        column.above = 20.0;
        column.outer = vec![
            Segment::arc(axis, V, top, Sense::Forward),
            Segment::line(top, far),
            Segment::line(far, foot),
            Segment::line(foot, V),
        ];
        let columns = [column];
        let each = [Pick {
            edge: pick,
            ask: 0,
            reach: 2.0,
        }];
        let (doc, settings) = (Document::default(), Settings::new());
        let run = |grant: u64, stop: &Stop| {
            let mut scratch = Scratch::new();
            let mut left = Budget::new(grant);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let taken = (&each[..], &[2.0][..], &[][..]);
            let paid = (&mut left, &mut cx);
            let got = into_walls(
                &body,
                &columns,
                taken,
                &BlendOptions {
                    surface_extension: SurfaceExtension::Follow,
                    ..BlendOptions::default()
                },
                true,
                paid,
            );
            let got = got.map(|i| match i {
                Into::Runs(runs, out) => (runs.iter().map(|r| r.vertex).collect(), out.len()),
                Into::Untold => (Vec::new(), usize::MAX),
            });
            (got, left.used(), scratch.charged())
        };
        let (got, used, noted) = run(100_000_000, &Stop::new());
        assert_eq!(got.unwrap(), (vec![v], 0));
        assert_eq!(noted, used);
        assert_eq!(run(used, &Stop::new()).0.unwrap(), (vec![v], 0));
        for grant in (0..16).map(|n| used * n / 16).chain([used - 1]) {
            let got = run(grant, &Stop::new()).0;
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{grant}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(run(used, &stop).0, Err(InsertError::Stopped)));
    }

    /// Two ends of one post, 2.5 wide at the plate's side, with the front's column feet at both. An end that has no
    /// room to run on keeps that column, so the other does not run on either, and the front carried on would keep
    /// plate: the route is not taken, in whichever order they are asked.
    #[test]
    fn a_front_goes_only_with_every_end_it_has() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut up = |ring: &[[f64; 2]], span: [f64; 2]| {
            let at = |i: usize| Point2::new(ring[i % ring.len()][0], ring[i % ring.len()][1]);
            let ring = (0..ring.len()).map(|i| Segment::line(at(i), at(i + 1)));
            let region = Region::new(ring.collect(), Vec::new(), doc.resolution()).unwrap();
            let span = span.map(Length::from_mm);
            let span = scx_make::Span::new(span[0], span[1]);
            scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
                .unwrap()
                .body
        };
        let plate = up(
            &[[-9.0, 0.0], [9.0, 0.0], [9.0, 12.0], [-9.0, 12.0]],
            [0.0, 30.0],
        );
        let ring = [
            [-1.25, -4.0],
            [1.25, -4.0],
            [1.25, 0.0],
            [2.85, 8.0],
            [-2.85, 8.0],
            [-1.25, 0.0],
        ];
        let post = up(&ring, [5.0, 40.0]);
        let body = boolean(&plate, &post, BooleanOp::Union, &mut plain.cx(&doc));
        let body = body.unwrap().body;
        let find = |a: Point3, b: Point3| {
            let mut all = body.edges().map(scx_brep::Edge::id);
            let on = |e: EdgeId, p: Point3| {
                let mut ends = ends(&body, e).into_iter().flatten();
                ends.any(|v| (body.vertex(v).unwrap().point() - p).length() < 1e-6)
            };
            all.find(|e| on(*e, a) && on(*e, b)).unwrap()
        };
        let p = Point3::new;
        let picks = [-1.0, 1.0].map(|x| find(p(1.25 * x, 0.0, 30.0), p(9.0 * x, 0.0, 30.0)));
        let on_side = [-1.0, 1.0].map(|x| find(p(1.25 * x, 0.0, 30.0), p(1.25 * x, 0.0, 5.0)));
        let wall = |x: f64| find(p(1.25 * x, 0.0, 30.0), p(2.85 * x, 8.0, 30.0));
        let over = [
            wall(-1.0),
            find(p(-2.85, 8.0, 30.0), p(2.85, 8.0, 30.0)),
            wall(1.0),
        ];
        let sides = faces_of(&body, picks[0]);
        let is_top = |f: &FaceId| {
            let plane = scx_bodyq::outward_plane(&body, *f);
            plane.is_ok_and(|p| p.outward.z > 0.9)
        };
        let top = *sides.iter().find(|f| is_top(f)).unwrap();
        let side = *sides.iter().find(|f| !is_top(f)).unwrap();
        let column = |face, feet: &[EdgeId], outline: &[[f64; 2]], frame: Frame| {
            let at = |i: usize| {
                let [x, y] = outline[i % outline.len()];
                Point2::new(x, y)
            };
            WallColumn {
                frame,
                outer: (0..outline.len())
                    .map(|i| Segment::line(at(i), at(i + 1)))
                    .collect(),
                holes: Vec::new(),
                below: 20.0,
                above: 20.0,
                below_outline: Vec::new(),
                tolerance: 1e-5,
                face,
                feet: feet.to_vec(),
                ends: Vec::new(),
                carried: None,
                leaning: None,
                standing: Vec::new(),
            }
        };
        let at_top = Frame::new(p(0.0, 0.0, 30.0), Vec3::Z, Vec3::X).unwrap();
        let of_w = column(
            top,
            &over,
            &[[-1.25, 0.0], [1.25, 0.0], [2.85, 8.0], [-2.85, 8.0]],
            at_top,
        );
        let at_side = Frame::new(p(0.0, 0.0, 0.0), Vec3::Y * -1.0, Vec3::X).unwrap();
        let box_ = [[-1.25, 5.0], [1.25, 5.0], [1.25, 30.0], [-1.25, 30.0]];
        let mut of_f = column(side, &on_side, &box_, at_side);
        let run = |asked: &[(usize, f64)], columns: &[WallColumn]| {
            let each: Vec<Pick> = asked
                .iter()
                .map(|&(i, reach)| Pick {
                    edge: picks[i],
                    ask: 0,
                    reach,
                })
                .collect();
            let reaches: Vec<f64> = asked.iter().map(|a| a.1).collect();
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let mut left = Budget::unlimited();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let taken = (&each[..], &reaches[..], &[][..]);
            match into_walls(
                &body,
                columns,
                taken,
                &BlendOptions {
                    surface_extension: SurfaceExtension::Follow,
                    ..BlendOptions::default()
                },
                true,
                (&mut left, &mut cx),
            ) {
                Ok(Into::Runs(runs, out)) => Some((runs.len(), out.len())),
                Ok(Into::Untold) => None,
                Err(e) => panic!("{e}"),
            }
        };
        let end =
            |i: usize| EndWall::new(&body, [on_side[i], picks[i]], (Vec::new(), None)).unwrap();
        let (small, large) = (1.0, 4.0);
        for i in 0..2 {
            of_f.ends = vec![end(i)];
            let columns = [of_w.clone(), of_f.clone()];
            assert_eq!(run(&[(i, small)], &columns), Some((1, 1)));
            assert_eq!(run(&[(i, large)], &columns), None);
        }
        of_f.ends = vec![end(0), end(1)];
        let columns = [of_w, of_f];
        for [i, j] in [[0, 1], [1, 0]] {
            assert_eq!(run(&[(i, small), (j, small)], &columns), Some((2, 1)));
            assert_eq!(run(&[(i, large), (j, small)], &columns), None);
            assert_eq!(run(&[(j, small), (i, large)], &columns), None);
            // an end of the column that nothing runs on at
            assert_eq!(run(&[(i, small)], &columns), None);
        }
    }

    /// The end is read whether the front turns out of the round wall or into it, at the grant it spends and at
    /// none less, and a stop ends the read; a column of more feet costs more in step.
    #[test]
    fn an_end_beside_a_front_is_read_and_paid() {
        let (doc, settings) = (Document::default(), Settings::new());
        for way in [[0.714, 0.700], [0.85, 0.527], [0.3, 0.954]] {
            let body = post(way);
            let read = |more: usize| {
                let (pick, v, column) = asked(&body, more);
                let (got, used) = paid(|budget, stop| {
                    let mut scratch = Scratch::new();
                    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                    let got = place(
                        &body,
                        (0, wall(&column)),
                        (pick, v, 4.0, false),
                        budget,
                        &cx,
                    )?;
                    Ok(got.map(|p| (p.vertex, p.height)))
                });
                let (at, height) = got.unwrap();
                assert_eq!(at, v);
                assert!((height - 10.0).abs() < 1e-9, "{height}");
                used
            };
            let [none, some, many] = [0, 40, 160].map(read);
            assert_eq!([some - none, many - none], [40, 160]);
        }
    }

    fn wall(c: &WallColumn) -> Standing<'_> {
        (c.face, &c.feet[..], None)
    }

    /// The pick's end at the post is one, also where the front runs on smoothly into the round wall; its end at the
    /// plate's corner is none.
    #[test]
    fn only_the_end_at_the_post_is_one() {
        // the front along the circle's own tangent
        let body = post([0.75, 0.661_437_827_766_147_7]);
        let (pick, v, column) = asked(&body, 0);
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let read = |at: (EdgeId, VertexId, f64, bool)| {
            place(&body, (0, wall(&column)), at, &mut Budget::unlimited(), &cx).unwrap()
        };
        assert!(read((pick, v, 4.0, false)).is_some());
        let far = ends(&body, pick).unwrap().into_iter().find(|w| *w != v);
        assert!(read((pick, far.unwrap(), 4.0, false)).is_none());
    }

    /// The solids on `parts`, each a rectangle `[x0, y0, x1, y1]` from `z` = 0 to its height, joined, with `skipped`
    /// edge slots left empty.
    fn blocks(parts: &[([f64; 4], f64)], skipped: u32) -> Brep {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut made: Option<Brep> = None;
        for &([x0, y0, x1, y1], h) in parts {
            let ring = super::super::outline_of(&corners([x0, y0, x1, y1]));
            let region = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(h));
            let one = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc)).unwrap();
            made = Some(match made {
                None => one.body,
                Some(m) => {
                    boolean(&m, &one.body, BooleanOp::Union, &mut plain.cx(&doc))
                        .unwrap()
                        .body
                }
            });
        }
        let mut body = made.unwrap();
        if skipped > 0 {
            let mut d = body.into_draft();
            d.skip(scx_brep::EntityKind::Edge, skipped).unwrap();
            body = d.finish(&doc).unwrap().0;
        }
        body
    }

    fn corners([x0, y0, x1, y1]: [f64; 4]) -> [Point2; 4] {
        let p = Point2::new;
        [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)]
    }

    fn outline(points: &[[f64; 2]]) -> Vec<Segment> {
        let at = |i: usize| Point2::new(points[i % points.len()][0], points[i % points.len()][1]);
        (0..points.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect()
    }

    /// A place on the top (`z` = 1) of a block 10 by 4: the cut goes over all of it. The column stands on `outer`.
    fn on_top(body: &Brep, outer: Vec<Segment>) -> (Place, WallColumn) {
        let (e, f) = (
            body.edges().next().unwrap().id(),
            body.faces().next().unwrap().id(),
        );
        let column = WallColumn {
            frame: Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
            outer,
            holes: Vec::new(),
            below: 1.0,
            above: 1.0,
            below_outline: Vec::new(),
            tolerance: 1e-5,
            face: f,
            feet: Vec::new(),
            ends: Vec::new(),
            carried: None,
            leaning: None,
            standing: Vec::new(),
        };
        let place = Place {
            vertex: body.vertices().next().unwrap().id(),
            pick: e,
            at: Point3::new(8.0, 0.0, 1.0),
            on_line: Point3::new(8.0, 0.0, 1.0),
            straight: true,
            on: Vec3::X,
            length: 8.0,
            up: Vec3::Z,
            out: Vec3::Y * -1.0,
            into: Vec3::Y,
            down: Vec3::Z * -1.0,
            reach: 4.0,
            height: 2.0,
            column: 0,
            side: f,
            front: f,
            foot: e,
            stood: e,
            stands: Stands::Before,
            ended: None,
            crossed: 0.0,
            both: false,
        };
        (place, column)
    }

    /// What `f` gives on a grant, with what it spent.
    fn on<T>(
        grant: u64,
        stop: &Stop,
        f: impl FnOnce(Paid<'_, '_, '_>) -> Result<T, InsertError>,
    ) -> (Result<T, InsertError>, u64) {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let mut left = Budget::new(grant);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let got = f((&mut left, &mut cx));
        assert_eq!(scratch.charged(), left.used());
        (got, left.used())
    }

    /// Whether the column on `outer` keeps only covered plate, with the work; the same on that work alone, and with
    /// one unit less or a stop the search ends as such.
    fn told(body: &Brep, outer: Vec<Segment>) -> (bool, u64) {
        let (place, column) = on_top(body, outer);
        let run =
            |grant, stop: &Stop| on(grant, stop, |paid| place.covered(body, &column, 2.0, paid));
        let (got, used) = run(u64::MAX, &Stop::new());
        let got = got.unwrap();
        assert_eq!(run(used, &Stop::new()).0.unwrap(), got);
        for grant in (0..16).map(|n| used * n / 16).chain([used - 1]) {
            let short = run(grant, &Stop::new()).0;
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{grant} of {used}: {short:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(run(used, &stop).0, Err(InsertError::Stopped)));
        (got, used)
    }

    /// A bare pocket 0.005 square behind a slot `w` wide is no covered plate, however thin the slot, so that the
    /// piece's whole area is under a zone times its length.
    #[test]
    fn a_bare_pocket_behind_a_thin_slot_is_told() {
        let body = blocks(&[([0.0, 0.0, 10.0, 4.0], 1.0)], 0);
        for w in [0.000_015, 0.000_019, 0.000_021, 0.000_03, 0.001] {
            let ring = outline(&[
                [2.0, -1.0],
                [2.005, -1.0],
                [2.005, 0.005],
                [2.0 + w, 0.005],
                [2.0 + w, 2.0],
                [2.0, 2.0],
            ]);
            assert!(!told(&body, ring).0, "{w}");
        }
        // a column off the place keeps nothing of it
        assert!(
            told(
                &body,
                outline(&[[2.0, -3.0], [4.0, -3.0], [4.0, -1.0], [2.0, -1.0]])
            )
            .0
        );
    }

    /// The pocket again, behind a neck that the post's own edge crosses: the post stands on the rest of the piece, and
    /// a point there does not tell for the pocket.
    #[test]
    fn a_neck_does_not_tell_for_the_pocket_behind_it() {
        let body = blocks(
            &[([0.0, 0.0, 10.0, 4.0], 1.0), ([1.0, 0.01, 3.0, 3.0], 3.0)],
            0,
        );
        for w in [0.000_015, 0.000_019, 0.000_021, 0.001] {
            let ring = outline(&[
                [2.0, -1.0],
                [2.005, -1.0],
                [2.005, 0.005],
                [2.0 + w, 0.005],
                [2.0 + w, 0.02],
                [2.9, 0.02],
                [2.9, 2.0],
                [2.0, 2.0],
            ]);
            assert!(!told(&body, ring).0, "{w}");
        }
        // without the pocket the post stands on all of it
        assert!(
            told(
                &body,
                outline(&[[2.0, 0.02], [2.9, 0.02], [2.9, 2.0], [2.0, 2.0]])
            )
            .0
        );
    }

    /// The strip that a loop is held to be is a bound: a thin wedge and a flat bow are within it, a bend and a pocket
    /// are not, wherever the loop starts.
    #[test]
    fn a_thin_piece_is_thin_all_along() {
        let line = |a: [f64; 2], b: [f64; 2]| {
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        };
        // an arc over the chord from (0, 0) to (2, 0), `h` high
        let bow = |h: f64| {
            let r = (1.0 + h * h) / (2.0 * h);
            let (a, b) = (Point2::new(0.0, 0.0), Point2::new(2.0, 0.0));
            let centre = Point2::new(1.0, h - r);
            vec![
                Segment::line(a, b),
                Segment::arc(centre, b, a, Sense::Forward),
            ]
        };
        let turned = |x: f64, y: f64| [0.6 * x - 0.8 * y, 0.8 * x + 0.6 * y];
        let wedge = |h: f64| {
            let p = [turned(0.0, 0.0), turned(5.0, 0.0), turned(5.0, h)];
            vec![line(p[0], p[1]), line(p[1], p[2]), line(p[2], p[0])]
        };
        let bend = outline(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.999_995, 1.0],
            [0.999_995, 0.000_005],
            [0.0, 0.000_005],
        ]);
        for (sides, thin) in [
            (bow(4e-6), true),
            (bow(1.1e-5), false),
            (wedge(9e-6), true),
            (wedge(1.1e-5), false),
            (bend, false),
        ] {
            for turn in 0..sides.len() {
                let mut sides = sides.clone();
                sides.rotate_left(turn);
                let got = on(u64::MAX, &Stop::new(), |paid| narrow(&sides, 1e-5, paid));
                assert_eq!(got.0.unwrap(), thin, "{sides:?}");
            }
        }
    }

    /// Beside a spline side the middle of the place tells only where it is proved out of the column, or proved in it
    /// and the post stands there: on the outline nothing is told.
    #[test]
    fn a_middle_on_the_outline_does_not_tell() {
        let body = blocks(&[([0.0, 0.0, 10.0, 4.0], 1.0)], 0);
        // the middle is (5, 2); a circle of radius 1 about (`x`, 2)
        for (x, covered) in [(5.0, false), (6.0, false), (6.000_004, false), (6.1, true)] {
            let p = |dx: f64| Point2::new(x + dx, 2.0);
            let ring = vec![
                Segment::arc(p(0.0), p(1.0), p(-1.0), Sense::Forward),
                Segment::arc(p(0.0), p(-1.0), p(1.0), Sense::Forward),
            ];
            let (_, column) = on_top(&body, ring.clone());
            let region = Region::new(ring, Vec::new(), Document::default().resolution()).unwrap();
            let kept = Kept {
                rings: vec![&column.outer],
                at: Point2::new(8.0, 0.0),
                sides: [
                    (Vec2::new(1.0, 0.0), [-8.0, 2.0]),
                    (Vec2::new(0.0, 1.0), [0.0, 4.0]),
                ],
                thick: 0.25,
                zone: 1e-5,
            };
            let got = on(u64::MAX, &Stop::new(), |paid| {
                Place::by_feet(&body, &column, (&kept, &region), paid)
            });
            assert_eq!(got.0.unwrap(), covered, "{x}");
        }
    }

    /// Empty edge slots are paid, 16 to a unit, and so are the sides of a column's outline and holes.
    #[test]
    fn slots_and_sides_are_paid_as_they_grow() {
        let parts = [([0.0, 0.0, 10.0, 4.0], 1.0)];
        let ring = || outline(&[[2.0, -3.0], [4.0, -3.0], [4.0, -1.0], [2.0, -1.0]]);
        let [none, some, many] = [0, 4096, 4 * 4096].map(|n| told(&blocks(&parts, n), ring()).1);
        assert_eq!([some - none, many - none], [256, 1024]);
        // a comb of `n` sides, turned so that its boxes meet
        let comb = |n: usize| {
            let mut at: Vec<[f64; 2]> = (0..n)
                .map(|i| {
                    [
                        2.0 + 0.001 * i as f64,
                        if (i + 1) % 4 < 2 { 1.0 } else { 2.0 },
                    ]
                })
                .collect();
            at.extend([[2.0 + 0.001 * n as f64, 0.5], [1.99, 0.5]]);
            let turned = at
                .iter()
                .map(|[x, y]| [0.6 * x - 0.8 * y, 0.8 * x + 0.6 * y]);
            outline(&turned.collect::<Vec<_>>())
        };
        let res = Document::default().resolution();
        let work = |sides: &[Segment], holes: &[&[Segment]]| {
            let (made, used) = on(u64::MAX, &Stop::new(), |paid| {
                region_of(sides, holes, res, paid)
            });
            assert!(made.unwrap().is_some());
            let short = on(used - 1, &Stop::new(), |paid| {
                region_of(sides, holes, res, paid)
            });
            assert!(matches!(short.0, Err(InsertError::Exhausted(_))));
            used
        };
        let [a, b, c] = [16, 64, 256].map(|n| work(&comb(n), &[]));
        assert!(b > 4 * a && c > 4 * b, "{a} {b} {c}");
        let around = outline(&[[-9.0, -9.0], [9.0, -9.0], [9.0, 9.0], [-9.0, 9.0]]);
        let [a, b, c] = [16, 64, 256].map(|n| work(&around, &[&comb(n)]));
        assert!(b > 4 * a && c > 4 * b, "in a hole: {a} {b} {c}");
    }

    /// The choices listed for other ends are paid as they are gone through, up to the first that is this end's.
    #[test]
    fn listed_choices_are_paid_as_they_grow() {
        let body = blocks(&[([0.0, 0.0, 10.0, 4.0], 1.0)], 0);
        let mut edges = body.edges();
        let (e, other) = (edges.next().unwrap(), edges.next().unwrap().id());
        let [v, w] = e.ends();
        let one = |edge, vertex, extension| crate::EdgeExtension {
            edge,
            extension,
            vertex,
        };
        for n in [0, 100, 400] {
            let mut listed = vec![one(other, None, SurfaceExtension::Tangent); n];
            listed.push(one(e.id(), Some(w), SurfaceExtension::Tangent));
            listed.push(one(e.id(), None, SurfaceExtension::Follow));
            listed.push(one(e.id(), Some(v), SurfaceExtension::Tangent));
            for (at, want, paid_for) in [
                (v, SurfaceExtension::Follow, n + 2),
                (w, SurfaceExtension::Tangent, n + 1),
            ] {
                let (got, used) = paid(|budget, stop| {
                    let every = SurfaceExtension::FollowUnlessLevel;
                    let got = extension_at_by(every, &listed, e.id(), at, || pay(budget, stop))?;
                    Ok(got)
                });
                assert_eq!((got, used), (Some(want), paid_for as u64));
                let free = crate::corner::extension_at(
                    SurfaceExtension::FollowUnlessLevel,
                    &listed,
                    e.id(),
                    at,
                );
                assert_eq!(free, got);
            }
        }
    }
}
