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

/// The prism of what a blend takes off a convex edge between two flat faces, over a stretch of it.
struct Lens {
    frame: Frame,
    /// The feet of the blend, the edge's line at the origin, counter-clockwise about it.
    feet: [Point2; 2],
    shape: Shape,
    long: f64,
    /// How far the middles of the two picks lie beyond its ends.
    picks: [f64; 2],
}

/// What bounds a [`Lens`] between the feet.
enum Shape {
    /// The chord.
    Chord,
    /// The arc of this radius.
    Arc(f64),
    /// Tangents of the conic of the factor `rho` that touches both faces at the feet, drawn in towards the
    /// edge by the part `short`: for a section of that form, or near it.
    Tangents { rho: f64, short: f64 },
}

impl Lens {
    /// The lens from `at` along `onward` to `to`, of the convex edge between two flat faces with the
    /// outward normals `out`.
    fn of(
        out: [Vec3; 2],
        (at, onward, to): (Point3, Vec3, Point3),
        picks: [f64; 2],
        (size, section, reach): (&Size, Section, f64),
    ) -> Option<Self> {
        let [(d0, b0), (d1, b1)] = Parted::rails_of(out, (size, reach), -1.0)?;
        let ((d0, b0), (d1, b1)) = if d0.cross(d1).dot(onward) > 0.0 {
            ((d0, b0), (d1, b1))
        } else {
            ((d1, b1), (d0, b0))
        };
        let frame = Frame::new(at, onward, d0)?;
        let seen = |v: Vec3| Point2::new(v.dot(frame.x().into()), v.dot(frame.y().into()));
        let feet = [seen(d0 * b0), seen(d1 * b1)];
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
    fn left_in(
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

    /// Whether anything of `body` lies in the prism over `span` of the edge, `in_by` inside its sides; `None` where the prism or the
    /// Boolean gives nothing.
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
            let out_of = |f| crate::cliff::outward_at(body, f, a.at);
            let Some(n) = out_of(f0).zip(out_of(f1)) else {
                continue;
            };
            let to = (a.at, a.onward, b.at);
            let (Some(pa), Some(pb)) = (edge_middle(body, a.edge), edge_middle(body, b.edge))
            else {
                continue;
            };
            let picks = [pa.distance(a.at), pb.distance(b.at)];
            let Some(lens) = Lens::of([n.0, n.1], to, picks, (&size, section, reach)) else {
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
fn bend_of(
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
