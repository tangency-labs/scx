// Written for solidcorex. Apache-2.0.
//! What the blend of a whole edge takes between two of its pieces, held against the blend of the pieces
//! (row PF14011).
//!
//! Two picked pieces of one straight edge that an opening parts are blended as one where the blend passes
//! beside the opening ([`super::parted_picks`]). Where more openings come out into that one, what stands
//! between them has an edge that nobody could pick, and the two blends may end on either side of it. What the
//! blend of the whole edge takes between two flat faces is a prism, a triangle at a chamfer and the corner
//! outside the arc at a round; nothing of it may be left between the picks ([`left_on_one_wall`]).

use super::{FIND, Meter, Parted, Quadric, character, edge_middle, one_size, stops};
use crate::insert::InsertError;
use crate::plan::Character;
use crate::{Bend, BlendAsk, BlendOptions, Size};
use scx_boolean::BooleanOp;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

/// How far inside the blend's section the result is read, by the radius or the chamfer's distance: the blend
/// itself lies on the section's side, and its edges on an opening's wall are not exact, so nearer to it a
/// Boolean does not tell.
const CLEAR: f64 = 1e-3;

/// As [`CLEAR`], of a section that is only about as full as a circle's.
const ABOUT: f64 = 0.1;

/// How much of half a pick is looked at in its middle ([`Lens::left_in`]).
const SLAB: f64 = 0.05;

/// How near a point is brought to its depth in both faces, in mm: far under what an outline is drawn in by.
const EVEN: f64 = 1e-10;

/// The prism of what a blend takes off a convex edge between two flat faces, over a stretch of it.
pub(super) struct Lens {
    frame: Frame,
    /// The feet of the blend, the edge's line at the origin, counter-clockwise about it.
    feet: [Point2; 2],
    shape: Shape,
    /// The two faces across the section, in the order of the feet.
    sides: [Side; 2],
    long: f64,
    /// How far the middles of the two picks lie beyond its ends.
    picks: [f64; 2],
}

/// What bounds a [`Lens`] between the feet.
#[derive(Clone, Copy)]
enum Shape {
    /// The chord.
    Chord,
    /// The arc of this radius.
    Arc(f64),
    /// Tangents of the conic of the factor `rho` that touches both faces at the feet, drawn in towards the
    /// edge by the part `short`: for a section of that form, or near it.
    Tangents { rho: f64, short: f64 },
}

/// A face of the edge across the section: its normal out of the part at the edge, and where it is a cylinder
/// along the edge, that one's centre and radius.
#[derive(Clone, Copy)]
struct Side {
    out: Vec2,
    round: Option<(Point2, f64)>,
}

impl Side {
    /// How deep `p` lies inside the face, and the direction further in there.
    fn depth(&self, p: Point2) -> Option<(f64, Vec2)> {
        let Some((c, r)) = self.round else {
            return Some((-(p - Point2::ORIGIN).dot(self.out), -self.out));
        };
        let to = c - p;
        let inward = Vec2::from(to.normalized()?);
        // the part on the centre's side of it, or on the other
        Some(if (c - Point2::ORIGIN).dot(self.out) < 0.0 {
            (r - to.length(), inward)
        } else {
            (to.length() - r, -inward)
        })
    }

    /// The point `deep` inside both faces, sought from `p`.
    fn inside([a, b]: [Self; 2], deep: f64, mut p: Point2) -> Option<Point2> {
        // Newton's steps double the digits: a start within the faces' bend needs four or five
        for _ in 0..12 {
            let ((da, na), (db, nb)) = (a.depth(p)?, b.depth(p)?);
            let (ea, eb) = (deep - da, deep - db);
            if ea.abs().max(eb.abs()) <= EVEN {
                return Some(p);
            }
            let det = na.cross(nb);
            if det.abs() <= FIND {
                return None;
            }
            let step = Vec2::new(ea * nb.y - eb * na.y, eb * na.x - ea * nb.x) * (1.0 / det);
            p += step;
        }
        None
    }

    /// The piece of the face from `p` to `q`, or of one beside it.
    fn piece(&self, p: Point2, q: Point2) -> Segment {
        self.round
            .map_or_else(|| Segment::line(p, q), |(c, _)| arc(c, p, q))
    }
}

/// The shorter arc about `c` from `p` to `q`.
fn arc(c: Point2, p: Point2, q: Point2) -> Segment {
    let sense = if (p - c).cross(q - c) > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(c, p, q, sense)
}

impl Lens {
    /// The corner outside the arc of radius `r` where a face is round, `in_by` inside its sides, its tips cut
    /// off as [`Self::outline`] does.
    fn round_outline(&self, r: f64, in_by: f64, tip: f64) -> Option<Vec<Segment>> {
        let [a, b] = self.sides;
        // from the edge into the part between the two
        let (na, nb) = (-a.out, -b.out);
        let way = (na + nb) * (1.0 / (1.0 + na.dot(nb)));
        let o = Side::inside(self.sides, r, Point2::ORIGIN + way * r)?;
        let corner = Side::inside(self.sides, in_by, Point2::ORIGIN + way * in_by)?;
        let back = corner - o;
        let end = |s: Side| -> Option<[Point2; 2]> {
            let foot = -s.depth(o)?.1;
            let bend = s.round.map_or(0.0, |(c, r)| {
                if (c - Point2::ORIGIN).dot(s.out) < 0.0 {
                    1.0 / r
                } else {
                    -1.0 / r
                }
            });
            let apart = 1.0 / (1.0 / r - bend);
            // somewhat wider than where the two are `tip` apart by their bends alone
            let far = 1.1 * ((2.0 * in_by + tip) * 2.0 * apart).sqrt() / r;
            let whole = scx_num::fmath::atan2(foot.cross(back), foot.dot(back));
            if far.is_nan() || far >= whole.abs() {
                return None;
            }
            let (sin, cos) = scx_num::fmath::sin_cos(far.copysign(whole));
            let turned = Vec2::new(foot.x * cos - foot.y * sin, foot.x * sin + foot.y * cos);
            let on = o + turned * (r + in_by);
            let (deep, inward) = s.depth(on)?;
            (deep - in_by >= tip).then(|| [on - inward * (deep - in_by), on])
        };
        let ([a0, a1], [b0, b1]) = (end(a)?, end(b)?);
        Some(vec![
            a.piece(corner, a0),
            Segment::line(a0, a1),
            arc(o, a1, b1),
            Segment::line(b1, b0),
            b.piece(b0, corner),
        ])
    }

    /// The lens from `at` along `onward` to `to`, of the convex edge between two faces with the outward
    /// normals `out`. The faces are flat, or for a round of a given radius cylinders along the edge; `None`
    /// for others.
    pub(super) fn of(
        (out, forms): ([Vec3; 2], [Quadric; 2]),
        (at, onward, to): (Point3, Vec3, Point3),
        picks: [f64; 2],
        (size, section, reach): (&Size, Section, f64),
    ) -> Option<Self> {
        let [(d0, b0), (d1, b1)] = Parted::rails_of(out, (size, reach), -1.0)?;
        let (o, f) = (out, forms);
        let ((d0, b0), (d1, b1), [n0, n1], [f0, f1]) = if d0.cross(d1).dot(onward) > 0.0 {
            ((d0, b0), (d1, b1), o, f)
        } else {
            ((d1, b1), (d0, b0), [o[1], o[0]], [f[1], f[0]])
        };
        let frame = Frame::new(at, onward, d0)?;
        let seen = |v: Vec3| Point2::new(v.dot(frame.x().into()), v.dot(frame.y().into()));
        let feet = [seen(d0 * b0), seen(d1 * b1)];
        let side = |n: Vec3, f: Quadric| {
            let round = match f {
                Quadric::Plane { .. } => None,
                // the faces' own size, not the one a chord or a width gives
                Quadric::Cone {
                    origin,
                    axis,
                    radius,
                    tan: 0.0,
                } if axis.cross(onward).length() <= FIND
                    && matches!((size, section), (Size::Radius(_), Section::Circle)) =>
                {
                    Some((seen(origin - at), radius))
                }
                Quadric::Cone { .. } => return None,
            };
            Some(Side {
                out: seen(n) - Point2::ORIGIN,
                round,
            })
        };
        let sides = [side(n0, f0)?, side(n1, f1)?];
        let half = 0.5 * scx_num::fmath::atan2(d0.cross(d1).length(), d0.dot(d1));
        // the weight of the circle's middle point, as a conic's
        let k = scx_num::fmath::sin(half);
        let shape = match section {
            Section::Chord => Shape::Chord,
            Section::Circle => Shape::Arc(b0 * scx_num::fmath::tan(half)),
            Section::Conic(rho) => Shape::Tangents {
                rho: rho.get(),
                short: CLEAR,
            },
            // it takes about what the circle between the same feet does
            _ => Shape::Tangents {
                rho: k / (1.0 + k),
                short: ABOUT,
            },
        };
        Some(Self {
            frame,
            feet,
            shape,
            sides,
            long: (to - at).dot(onward),
            picks,
        })
    }

    /// The section's outline, `in_by` inside its sides; `None` where that leaves nothing.
    fn outline(&self, in_by: f64, tip: f64) -> Option<Vec<Segment>> {
        let c = Point2::ORIGIN;
        let [a, b] = self.feet;
        let unit = |v: Vec2| v.normalized().map(Vec2::from);
        let (da, db) = (unit(a - c)?, unit(b - c)?);
        let bis = unit(da + db)?;
        // the sine of half the angle between the faces
        let sin = bis.cross(db).abs();
        if let Shape::Tangents { rho, short } = self.shape {
            // each tangent by where it meets the two faces, as parts of the way from the edge to the foot: the
            // one in the middle at 1 - rho on both, one near either foot
            let (k, mid) = (rho / (1.0 - rho), 1.0 - rho);
            let near = 0.25 * rho.min(0.4);
            let turn = near / ((1.0 - near) * k);
            let (long, low) = (1.0 - near, turn / (k + turn));
            // where the middle one meets those
            let x = (1.0 - mid / low) / (1.0 / long - 1.0 / low);
            let at = |x: f64, y: f64| {
                let p = c + (a - c) * (x * (1.0 - short)) + (b - c) * (y * (1.0 - short));
                p + bis * (in_by / sin)
            };
            let pts = [
                at(0.0, 0.0),
                at(long, 0.0),
                at(x, mid - x),
                at(mid - x, x),
                at(0.0, long),
            ];
            let next = pts.iter().cycle().skip(1);
            return Some(
                pts.iter()
                    .zip(next)
                    .map(|(p, q)| Segment::line(*p, *q))
                    .collect(),
            );
        }
        if let Shape::Arc(r) = self.shape {
            if self.sides.iter().any(|s| s.round.is_some()) {
                return self.round_outline(r, in_by, tip);
            }
            let o = c + bis * (r / sin);
            // the tip between the arc and each face is cut off where it is `tip` wide: nothing that can be
            // seen lies in it, and an outline that ends at no angle is no region
            let far = ((2.0 * in_by + tip) * (2.0 * r - tip)).sqrt();
            if far.is_nan() || far >= (a - c).length() {
                return None;
            }
            let away = |d: Vec2| unit(bis - d * bis.dot(d));
            let at = |p: Point2, d: Vec2| {
                let (q, n) = (p - d * far, away(d)?);
                Some([q + n * in_by, q + n * (in_by + tip)])
            };
            let ([a0, a1], [b0, b1]) = (at(a, da)?, at(b, db)?);
            let c = c + bis * (in_by / sin);
            return Some(vec![
                Segment::line(c, a0),
                Segment::line(a0, a1),
                Segment::arc(o, a1, b1, Sense::Reversed),
                Segment::line(b1, b0),
                Segment::line(b0, c),
            ]);
        }
        // about the centre of the circle within the triangle
        let (la, lb, lc) = ((b - c).length(), (a - c).length(), (b - a).length());
        let round = la + lb + lc;
        let within = (a - c).cross(b - c).abs() / round;
        let k = 1.0 - in_by / within;
        if k.is_nan() || k <= 0.0 {
            return None;
        }
        let m = c + ((a - c) * la + (b - c) * lb) * (1.0 / round);
        let [c, a, b] = [c, a, b].map(|p| m + (p - m) * k);
        Some(vec![
            Segment::line(c, a),
            Segment::line(a, b),
            Segment::line(b, c),
        ])
    }

    /// Whether the blend `out` leaves anything of the prism, [`CLEAR`] or [`ABOUT`] inside its
    /// section and deeper than the part's tolerance, as [`Self::meets`]. What is thinner than that,
    /// and the tips beside the feet of a section that is no chord, are not seen. Where something is there in
    /// the middle of either pick as well, the blend is not of this section (a round wider than the edge's
    /// face, which ends on that face's far edge), and nothing is said to be left.
    pub(super) fn left_in(
        &self,
        out: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        let least = cx.doc.resolution().approx().mm();
        let in_by = match self.shape {
            Shape::Arc(r) => least.max(CLEAR * r),
            Shape::Chord => {
                let [a, b] = self.feet.map(|p| (p - Point2::ORIGIN).length());
                least.max(CLEAR * a.min(b))
            }
            Shape::Tangents { .. } => least,
        };
        // perf: PF14011: one Boolean, and for a blend that is then refused two more
        let left = self.meets(out, in_by, [0.0, self.long], m, cx)?;
        if left != Some(true) {
            return Ok(left);
        }
        let [a, b] = self.picks;
        for span in [
            [-a * (1.0 + SLAB), -a],
            [b, b * (1.0 + SLAB)].map(|z| self.long + z),
        ] {
            match self.meets(out, in_by, span, m, cx)? {
                Some(false) => {}
                Some(true) => return Ok(Some(false)),
                None => return Ok(None),
            }
        }
        Ok(Some(true))
    }

    /// Whether `body` has anything in the prism, as [`Self::meets`]; of a section that is only known about, in
    /// the triangle that holds it.
    pub(super) fn any_in(
        &self,
        body: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        let whole = Self {
            shape: match self.shape {
                Shape::Tangents { .. } => Shape::Chord,
                shape => shape,
            },
            ..*self
        };
        whole.meets(body, 0.0, [0.0, self.long], m, cx)
    }

    /// Whether anything of `body` lies in the prism over `span` of the edge, `in_by` inside its
    /// sides; `None` where the prism or the Boolean gives nothing.
    fn meets(
        &self,
        body: &Brep,
        in_by: f64,
        span: [f64; 2],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        // a width of just the resolution is there still, whatever the last digits say
        let tip = cx.doc.resolution().zone().mm() * (1.0 + FIND);
        let Some(outline) = self.outline(in_by, tip) else {
            return Ok(None);
        };
        let Some(prism) = m.prism(&self.frame, outline, Vec::new(), span, cx)? else {
            return Ok(None);
        };
        let met = m.op(&prism, body, BooleanOp::Intersect, cx)?;
        Ok(met.map(|x| x.body.faces().len() > 0))
    }
}

/// Whether the blend `out` of picks parted by an opening ([`super::parted_picks`]) leaves something of
/// what the whole edge's blend takes between two of them, in the middle of its section ([`Lens::left_in`]).
/// Where the Boolean doesn't tell, it is taken as left. Read at a convex edge between two flat faces; any
/// other passes.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn left_on_one_wall(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    out: &Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some((size, section, reach)) = one_size(asks, opts) else {
        return Ok(false);
    };
    let flat = |f| matches!(Quadric::of(body, f), Some(Quadric::Plane { .. }));
    let ends = super::parted_ends(body, asks);
    for (i, a) in ends.iter().enumerate() {
        m.pay((ends.len() - i) as u64, cx)?;
        for b in ends.iter().skip(i + 1) {
            if !(a.faces_across(b, body, reach) && a.faces.into_iter().all(flat))
                || bend_of(body, a.edge, reach, m, cx)? != Some(Bend::Convex)
            {
                continue;
            }
            let [f0, f1] = a.faces;
            let read = |f| crate::cliff::outward_at(body, f, a.at).zip(Quadric::of(body, f));
            let Some(((n0, q0), (n1, q1))) = read(f0).zip(read(f1)) else {
                continue;
            };
            let to = (a.at, a.onward, b.at);
            let (Some(pa), Some(pb)) = (edge_middle(body, a.edge), edge_middle(body, b.edge))
            else {
                continue;
            };
            let picks = [pa.distance(a.at), pb.distance(b.at)];
            let Some(lens) = Lens::of(([n0, n1], [q0, q1]), to, picks, (&size, section, reach))
            else {
                continue;
            };
            if lens.left_in(out, m, cx)?.unwrap_or(true) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The bend of the sharp edge `e`; `None` where it is not one.
pub(super) fn bend_of(
    body: &Brep,
    e: EdgeId,
    reach: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Bend>, InsertError> {
    let before = m.budget.used();
    let bend = character(body, e, reach, &mut m.budget, cx.stop);
    cx.scratch
        .note_charged(m.budget.used().saturating_sub(before));
    match bend {
        Ok(Character::Sharp(b)) => Ok(Some(b)),
        Err(e) if stops(e.kind()) => Err(InsertError::Plan(e)),
        Ok(_) | Err(_) => Ok(None),
    }
}
