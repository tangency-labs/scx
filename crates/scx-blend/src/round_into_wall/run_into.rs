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
//! All ends are decided before a column goes: `F`'s goes only where the blend runs on at every pick's end it
//! has, and an end that then has to keep its column does not run on either. So the order of the picks says nothing.
//!
//! What `W`'s column gives back past the pick's end, for a blend that ends there, is left out too: this
//! one runs on, and behind the post's far side the plate is rounded as it is before it.

use std::collections::BTreeSet;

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

use super::{
    Boxed, Cut, GROW, Hull, Pick, REACH, RoundWall, WallColumn, column_above, end_vertex, ends,
    leaving, way_seen,
};
use crate::balance::{noted, on_balance};
use crate::carry_on::{stopped, stops};
use crate::corner::{EdgeExtension, SurfaceExtension, extension_at_by};
use crate::edge_reach::{Found, Framed, Piece, poles};
use crate::fill_past_rim::{SQUARE, frame_square_to, seen};
use crate::insert::InsertError;
use crate::opening::pay;
use crate::past_opening::{faces_of, prism};

/// How far past the pick's end the blend may run on, in its reaches: the longest first.
const LENGTHS: [f64; 3] = [REACH, 0.5 * REACH, 0.25 * REACH];

/// How far over and under the plate's face its edges are looked for, in the blend's reaches: no farther than half
/// the post's height over the plate.
const LAYER: f64 = 0.0625;

/// An end where the blend runs on into the wall.
pub(super) struct Past {
    /// The pick's end.
    pub vertex: VertexId,
    /// The box before the pick's other face whose material is taken away for the blend.
    pub front: Brep,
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
}

impl Place {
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

    /// [`Self::before`], made; `None` where another pick's cut lies in it, for it is given back whole.
    fn taken_away(
        &self,
        body: &Brep,
        to: f64,
        column: &WallColumn,
        (each, cuts): (&[Pick], &[Cut]),
        paid: Paid<'_, '_, '_>,
    ) -> Result<Option<Brep>, InsertError> {
        let Some((frame, outline, span)) = self.before(body, to) else {
            return Ok(None);
        };
        let clear = Boxed::of_outline(&frame, &outline, span).is_some_and(|b| {
            let hull = Hull::from(&b);
            let mut others = each.iter().zip(cuts).filter(|(p, _)| p.edge != self.pick);
            others.all(|(_, q)| !q.meets(&hull, -column.tolerance))
        });
        if !clear {
            return Ok(None);
        }
        block(&frame, outline, span, paid)
    }

    /// The box before `side`, from [`GROW`] reaches beside the pick to `to` past its end, as deep along `side`
    /// and as far as the part goes.
    fn before(&self, body: &Brep, to: f64) -> Option<(Frame, Vec<Segment>, [f64; 2])> {
        let frame = frame_square_to(self.at, self.out)?;
        let corners = body.bounding_box()?.corners();
        let far = corners.iter().map(|c| (*c - self.at).dot(self.out));
        let far = far.fold(0.0_f64, f64::max) + self.reach;
        let grown = GROW * self.reach;
        // what stands over `A` is taken away already; a slanted `A` leaves a wedge under it
        let square = self.up.dot(self.out).abs() <= SQUARE;
        let top = if square { 0.0 } else { -grown };
        let at = |x: f64, s: f64| self.at + self.on * x + self.down * s;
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
    (each, reaches): (&[Pick], &[f64]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Place>, InsertError> {
    let mut out = Vec::new();
    for (p, &reach) in each.iter().zip(reaches) {
        pay(budget, cx.stop)?;
        let tol = body.resolution().approx().mm();
        let Some(EdgeShape::Curve { curve, interval }) =
            body.edge(p.edge).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        let line = curve.line_within_paid(*interval, tol, || pay(budget, cx.stop))?;
        if line.is_none() {
            continue;
        }
        for v in ends(body, p.edge).into_iter().flatten() {
            for (i, c) in columns.iter().enumerate() {
                pay(budget, cx.stop)?;
                out.extend(place(body, (i, c), (p.edge, v, reach), budget, cx)?);
            }
        }
    }
    Ok(out)
}

/// The end `v` of `pick` beside the wall of `column`, where that is as the module says.
fn place(
    body: &Brep,
    (i, column): (usize, &WallColumn),
    (pick, v, reach): (EdgeId, VertexId, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Place>, InsertError> {
    let tol = body.resolution().approx().mm();
    let sides = faces_of(body, pick);
    let over = column.face;
    let (Some(vertex), Some(&side)) = (body.vertex(v), sides.iter().find(|f| **f != over)) else {
        return Ok(None);
    };
    if !sides.contains(&over) || column.carried.is_some() {
        return Ok(None);
    }
    // `W` by its foot here, `F` by its own, and the crease between them
    let mut wall = None;
    for &g in &column.feet {
        pay(budget, cx.stop)?;
        if ends(body, g).is_some_and(|vs| vs.contains(&v)) {
            wall = faces_of(body, g).into_iter().find(|w| *w != over);
        }
    }
    let Some(wall) = wall else {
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
            crease = on.into_iter().find(|f| *f != wall).map(|f| (f, e));
        }
    }
    let (Some((front, foot)), Some((across, crease))) = (front, crease) else {
        return Ok(None);
    };
    if across != front || front == wall {
        return Ok(None);
    }
    let normal = |f| scx_bodyq::outward_plane(body, f).ok().map(|p| p.outward);
    let (Some(up), Some(facing)) = (normal(over), normal(side)) else {
        return Ok(None);
    };
    // the crease runs up from here in the plane of `side`
    let EdgeShape::Curve { curve, interval } = crease.shape() else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || pay(budget, cx.stop))?;
    let at = vertex.point();
    let far = crease.ends().into_iter().find(|w| *w != v);
    let far = far.and_then(|w| body.vertex(w)).map(|w| w.point() - at);
    let (Some(_), Some(far)) = (line, far) else {
        return Ok(None);
    };
    if far.dot(facing).abs() > tol || far.dot(up) <= tol {
        return Ok(None);
    }
    // one wall in two faces is followed as one ([`super::standing`])
    let two = BTreeSet::from([wall, front]);
    let read = crate::keep_features::read_walls(body, &two, budget, cx)?;
    if let [a, b] = read.as_slice()
        && crate::keep_features::one_wall(body, a, b)
    {
        return Ok(None);
    }
    // along one of the two faces, away from the other's outer side
    let away = |own: Vec3, other: Vec3| {
        let w = (own * other.dot(own) - other).normalized();
        w.map(Vec3::from)
    };
    let back = leaving(body, pick, v).and_then(Vec3::normalized);
    let (Some(back), Some(into), Some(down)) = (back, away(up, facing), away(facing, up)) else {
        return Ok(None);
    };
    let others = ends(body, pick).into_iter().flatten();
    let others = others.filter_map(|w| body.vertex(w));
    let length = others.map(|w| (w.point() - at).length());
    Ok(Some(Place {
        vertex: v,
        pick,
        at,
        on: Vec3::from(back) * -1.0,
        length: length.fold(0.0_f64, f64::max),
        up,
        out: facing,
        into,
        down,
        reach,
        height: far.dot(up),
        column: i,
        side,
        front,
        foot,
    }))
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
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(corners) = solid.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let far = corners.iter().map(|c| (*c - place.at).length());
    let w = 2.0 * far.fold(place.reach, f64::max);
    let Some(frame) = frame_square_to(place.at, out * -1.0) else {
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
    /// What is taken away before the pick's side, where the blend can run on.
    front: Option<Brep>,
}

/// Where the blends of the picks `each` run on into a wall at their end (module docs). `cuts` are what each
/// can take, `asked` what a pick's end is closed with (for all, and the ends listed), and `alone` is unset where some picks are blended
/// already. Every step is paid from what is left.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn into_walls(
    body: &Brep,
    columns: &[WallColumn],
    (each, reaches, cuts): (&[Pick], &[f64], &[Cut]),
    (every, listed): (SurfaceExtension, &[EdgeExtension]),
    alone: bool,
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Into, InsertError> {
    let read = noted(left, cx, |left, cx| {
        places(body, columns, (each, reaches), left, cx)
    })?;
    let mut all = Vec::with_capacity(read.len());
    for place in &read {
        let Some(column) = columns.get(place.column) else {
            return Ok(Into::Untold);
        };
        let above = on_left((&mut *left, &mut *cx), |cx| column_above(column, cx))?;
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
        let mut front = None;
        if alone
            && let Some(length) = run_on(body, place, (column, &above), (&mut *left, &mut *cx))?
        {
            pay_all(each.len(), left, cx)?;
            front = place.taken_away(body, length, column, (each, cuts), (&mut *left, &mut *cx))?;
        }
        all.push(Decided {
            above,
            fronts,
            planned,
            front,
        });
    }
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
    let mut runs: Vec<Past> = Vec::new();
    let mut out = BTreeSet::new();
    for (place, end) in read.iter().zip(all) {
        if let Some(front) = end.front {
            runs.push(Past {
                vertex: place.vertex,
                front,
            });
            out.extend(end.fronts);
            continue;
        }
        let Some(column) = columns.get(place.column) else {
            return Ok(Into::Untold);
        };
        // the column itself would keep plate beside the pick that no post stands on
        if column.leaning.is_none() && !place.covered(body, column, 0.0, (&mut *left, &mut *cx))? {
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

/// How far past `place` the blend runs on into the wall of the column, `above` as carried on through the face.
fn run_on(
    body: &Brep,
    place: &Place,
    (column, above): (&WallColumn, &Brep),
    (left, cx): Paid<'_, '_, '_>,
) -> Result<Option<f64>, InsertError> {
    for length in LENGTHS.map(|l| l * place.reach) {
        let Some(tail) = place.sections([0.5 * length, length], (&mut *left, &mut *cx))? else {
            return Ok(None);
        };
        if within(&tail, above, (&mut *left, &mut *cx))? == Some(true)
            && (column.leaning.is_some()
                || place.covered(body, column, length, (&mut *left, &mut *cx))?)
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
                (SurfaceExtension::Follow, &[]),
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
                (SurfaceExtension::Follow, &[]),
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
                    let got = place(&body, (0, &column), (pick, v, 4.0), budget, &cx)?;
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
        let read = |at: (EdgeId, VertexId, f64)| {
            place(&body, (0, &column), at, &mut Budget::unlimited(), &cx).unwrap()
        };
        assert!(read((pick, v, 4.0)).is_some());
        let far = ends(&body, pick).unwrap().into_iter().find(|w| *w != v);
        assert!(read((pick, far.unwrap(), 4.0)).is_none());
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
        let one = |edge, vertex, extension| EdgeExtension {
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
