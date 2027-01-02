// Written for solidcorex. Apache-2.0.
//! What the blend of a whole edge takes between two of its pieces, held against the blend of the pieces
//! (row PF14011).
//!
//! Two picked pieces of one straight edge that an opening parts are blended as one where the blend passes
//! beside the opening ([`super::parted_picks`]). Where more openings come out into that one, what stands
//! between them has an edge that nobody could pick, and the two blends may end on either side of it. What the
//! blend of the whole edge takes between two flat faces is a prism, a triangle at a chamfer and the corner
//! outside the arc at a round; nothing of it may be left between the picks ([`left_on_one_wall`]).
//!
//! The result is read twice ([`Lens::stands`]): by a Boolean with the prism drawn in by a thousandth, and for
//! what is thinner, beside the blend's feet or all along it, by the edges of the result, up to the resolution.
//! A blend wider than one of the edge's faces leaves more than its prism says; it is held against the section
//! it then has ([`Lens::left_in`]). Not read: a concave edge, a face that is neither flat nor a cylinder along
//! the edge. A conic or a smooth section is read by the Boolean alone, by its tangents.

use super::{FIND, Meter, Parted, Quadric, character, edge_middle, one_size, stops};
use crate::insert::InsertError;
use crate::plan::Character;
use crate::{Bend, BlendAsk, BlendOptions, Size};
use scx_boolean::BooleanOp;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

/// How far inside the blend's section the result is read by a Boolean, by the radius or the chamfer's distance: the blend
/// itself lies on the section's side, and its edges on an opening's wall are not exact, so nearer to it a
/// Boolean does not tell.
const CLEAR: f64 = 1e-3;

/// As [`CLEAR`], of a section that is only about as full as a circle's.
const ABOUT: f64 = 0.1;

/// How much of half a pick is looked at in its middle ([`Lens::left_in`]).
const SLAB: f64 = 0.05;

/// How near to a foot of the blend an edge of the result runs along it, by the resolution ([`Lens::foot_runs`]).
const NEAR_FOOT: f64 = 0.25;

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
    picks: [Pick; 2],
    /// The face, by its place in `feet`, that the blend is cut off on at its far edge, and how far that is.
    cut: Option<(usize, f64)>,
}

/// A pick beside a [`Lens`], and how far its middle lies beyond the end there.
#[derive(Clone, Copy)]
pub(super) struct Pick {
    pub(super) edge: EdgeId,
    pub(super) half: f64,
}

/// What bounds a [`Lens`] between the feet.
#[derive(Clone, Copy)]
enum Shape {
    /// The chord.
    Chord,
    /// The arc of the radius `r` about `o`.
    Arc { r: f64, o: Point2 },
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
        picks: [Pick; 2],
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
            Section::Circle => {
                let r = b0 * scx_num::fmath::tan(half);
                let bis = Vec2::from(
                    (feet[0] + (feet[1] - Point2::ORIGIN) - Point2::ORIGIN).normalized()?,
                );
                Shape::Arc {
                    r,
                    o: Point2::ORIGIN + bis * (r / k),
                }
            }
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
            cut: None,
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
        // into the part, square to each face
        let (na, nb) = (unit(bis - da * bis.dot(da))?, unit(bis - db * bis.dot(db))?);
        let first = c + bis * (in_by / sin);
        // the outline's point at the height `h` over the face of `d`, by how far along it
        let ends = |t: f64, d: Vec2, n: Vec2| {
            let least = (first - c).dot(d);
            (t > least).then(|| [c + d * t + n * in_by, c + d * t + n * (in_by + tip)])
        };
        let mut lines = vec![first];
        let bow = if let Shape::Arc { r, o } = self.shape {
            if self.sides.iter().any(|s| s.round.is_some()) {
                return self.round_outline(r, in_by, tip);
            }
            // the tip between the arc and each face is cut off where it is `tip` wide: nothing that can be
            // seen lies in it, and an outline that ends at no angle is no region
            let rho = r + in_by;
            let at = |d: Vec2, n: Vec2| {
                let low = (o - c).dot(n) - in_by - tip;
                ends((o - c).dot(d) - (rho * rho - low * low).sqrt(), d, n)
            };
            let ([a0, a1], [b0, b1]) = (at(da, na)?, at(db, nb)?);
            lines.extend([a0, a1, b1, b0]);
            Some((o, rho))
        } else {
            // from the chord towards the edge
            let m = unit(b - a)?;
            let m = Vec2::new(-m.y, m.x);
            let m = if (c - a).dot(m) < 0.0 { -m } else { m };
            let at = |foot: Point2, d: Vec2, n: Vec2| {
                let back = (in_by - in_by * n.dot(m)) / d.dot(m);
                ends((foot - c).dot(d) + back, d, n).map(|p| p[0])
            };
            lines.extend([at(a, da, na)?, at(b, db, nb)?]);
            None
        };
        self.cut_off(lines, bow, in_by, [(da, na), (db, nb)])
    }

    /// The outline through `pts` from the corner at the edge on, the piece in the middle an arc where `bow`
    /// gives its centre and radius, cut off at the far edge of a face that the blend ends on ([`Self::cut`]).
    fn cut_off(
        &self,
        mut pts: Vec<Point2>,
        bow: Option<(Point2, f64)>,
        in_by: f64,
        faces: [(Vec2, Vec2); 2],
    ) -> Option<Vec<Segment>> {
        let c = Point2::ORIGIN;
        // the two ends of the piece that is no face's
        let (i, j) = if bow.is_some() { (2, 3) } else { (1, 2) };
        let (p, q) = (*pts.get(i)?, *pts.get(j)?);
        let mut ends = [p, q];
        if let Some((k, far)) = self.cut {
            let (d, n) = *faces.get(k)?;
            let far = far - in_by;
            let along = |p: Point2| (p - c).dot(d);
            let [within, over] = if k == 0 { [q, p] } else { [p, q] }.map(along);
            if far <= within.max(along(*pts.first()?)) {
                return None;
            }
            if far < over {
                let high = if let Some((o, rho)) = bow {
                    let off = far - along(o);
                    (o - c).dot(n) - (rho * rho - off * off).sqrt()
                } else {
                    let way = q - p;
                    (p + way * ((far - along(p)) / way.dot(d)) - c).dot(n)
                };
                if high.is_nan() || high <= in_by {
                    return None;
                }
                let [low, top] = [in_by, high].map(|h| c + d * far + n * h);
                *ends.get_mut(k)? = top;
                // the cut's two points stand for that end and what lies beyond it on that face
                if k == 0 {
                    pts.splice(1..j, [low, top]);
                } else {
                    pts.splice(j.., [top, low]);
                }
            }
        }
        let next = pts.iter().cycle().skip(1);
        let piece = |(p, q): (&Point2, &Point2)| match bow {
            Some((o, _)) if [*p, *q] == ends => Segment::arc(o, *p, *q, Sense::Reversed),
            _ => Segment::line(*p, *q),
        };
        Some(pts.iter().zip(next).map(piece).collect())
    }

    /// The blend's section where the face `k` ends `far` from the edge, before the blend's foot there: cut
    /// off at that face's far edge, or `kept` with its foot on that edge. `None` where it is not read.
    fn narrower(&self, (k, far): (usize, f64), kept: bool) -> Option<Self> {
        if self.sides.iter().any(|s| s.round.is_some()) {
            return None;
        }
        let mut out = Self {
            cut: Some((k, far)),
            ..*self
        };
        let c = Point2::ORIGIN;
        let j = 1 - k;
        let d = Vec2::from((*self.feet.get(k)? - c).normalized()?);
        let on = c + d * far;
        match self.shape {
            Shape::Tangents { .. } => return None,
            _ if !kept => return Some(out),
            Shape::Chord => {}
            Shape::Arc { r, .. } => {
                // the ball on that edge that touches the other face
                let n = -self.sides.get(j)?.out;
                let d = Vec2::from((*self.feet.get(j)? - c).normalized()?);
                let off = r - (on - c).dot(n);
                let t = (on - c).dot(d) + (r * r - off * off).sqrt();
                if t.is_nan() || t <= 0.0 {
                    return None;
                }
                *out.feet.get_mut(j)? = c + d * t;
                out.shape = Shape::Arc {
                    r,
                    o: c + d * t + n * r,
                };
            }
        }
        *out.feet.get_mut(k)? = on;
        out.cut = None;
        Some(out)
    }

    /// The one face that ends before the blend's foot on it, over the middle of both picks at the same
    /// distance from the edge and along it, and that distance. `None` where there is none, or it is not read.
    fn far_edge(
        &self,
        body: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<(usize, f64)>, InsertError> {
        let [a, b] = self.picks;
        let mut read = [[f64::INFINITY; 2]; 2];
        for ((pick, at), read) in [(a, -a.half), (b, self.long + b.half)]
            .into_iter()
            .zip(&mut read)
        {
            let slab = SLAB * pick.half;
            for f in super::faces_of(body, pick.edge) {
                let uses = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
                for u in uses.flat_map(scx_brep::Loop::uses) {
                    m.pay(1, cx)?;
                    let e = u.edge();
                    if e.id() == pick.edge {
                        continue;
                    }
                    let Some(hull) = hull_of(e, m, cx)? else {
                        continue;
                    };
                    let hull: Vec<_> = hull.into_iter().map(|p| self.place(p)).collect();
                    let range = |over: &dyn Fn(&(Point2, f64)) -> f64| {
                        hull.iter()
                            .map(over)
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                                (l.min(x), h.max(x))
                            })
                    };
                    let (low, high) = range(&|p| p.1);
                    // off the slab looked at in the middle of the pick
                    if high < at - slab || low > at + slab {
                        continue;
                    }
                    for (k, far) in read.iter_mut().enumerate() {
                        let (Some(foot), Some(side)) = (self.feet.get(k), self.sides.get(k)) else {
                            continue;
                        };
                        let long = (*foot - Point2::ORIGIN).length();
                        let d = (*foot - Point2::ORIGIN) * (1.0 / long);
                        let near = FIND * long;
                        let o = Point2::ORIGIN;
                        let (under, over) = range(&|p| (p.0 - o).dot(side.out));
                        if under.abs().max(over.abs()) > near {
                            continue;
                        }
                        let (l, h) = range(&|p| (p.0 - o).dot(d));
                        if h - l > near || low > at - slab || high < at + slab {
                            // slant, bent or ending there: no one section
                            if l < long - near {
                                return Ok(None);
                            }
                        } else if l > near {
                            *far = far.min(l);
                        }
                    }
                }
            }
        }
        let [a, b] = read;
        let mut short = None;
        for (k, (x, y)) in a.into_iter().zip(b).enumerate() {
            let Some(foot) = self.feet.get(k) else {
                continue;
            };
            let long = (*foot - Point2::ORIGIN).length();
            let near = FIND * long;
            if x.min(y) >= long - near {
                continue;
            }
            if short.is_some() || (x - y).abs() > near {
                return Ok(None);
            }
            short = Some((k, x));
        }
        Ok(short)
    }

    /// Whether the blend `out` of `body` leaves anything of the prism, as
    /// [`Self::stands`].
    ///
    /// A blend wider than one of the edge's faces is of another section and leaves more, all along the edge.
    /// Where that is so in the middle of both picks, the prism is that section's ([`Self::narrower`]), by the
    /// width of the face there. The blend's foot on the other face has to run where that section has it and the
    /// two middles have to be clear of it: what is left between the picks then lies in what the blend leaves on
    /// them. Where no such section is read, the first answer stands.
    pub(super) fn left_in(
        &self,
        body: &Brep,
        out: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        let least = cx.doc.resolution().approx().mm();
        let in_by = match self.shape {
            Shape::Arc { r, .. } => least.max(CLEAR * r),
            Shape::Chord => {
                let [a, b] = self.feet.map(|p| (p - Point2::ORIGIN).length());
                least.max(CLEAR * a.min(b))
            }
            Shape::Tangents { .. } => least,
        };
        // perf: PF14011: one Boolean and the edges of the result; for a blend that is then refused, or wider
        // than a face of the edge, up to eight more
        let left = self.stands(out, in_by, [0.0, self.long], m, cx)?;
        if left == Some(false) {
            return Ok(left);
        }
        if self.on_picks(out, in_by, m, cx)? != Some([true, true]) {
            return Ok(left);
        }
        let Some(far) = self.far_edge(body, m, cx)? else {
            return Ok(left);
        };
        for kept in [false, true] {
            let Some(lens) = self.narrower(far, kept) else {
                continue;
            };
            // what of the two the picks have is told by the blend's foot on the other face
            if !lens.foot_runs(out, 1 - far.0, m, cx)? {
                continue;
            }
            if lens.on_picks(out, in_by, m, cx)? == Some([false, false])
                && lens.stands(out, in_by, [0.0, self.long], m, cx)? == Some(false)
            {
                return Ok(Some(false));
            }
        }
        Ok(left)
    }

    /// Whether an edge of `out` runs along the blend's foot on the face `k` over the middle of both picks, nearer
    /// to it than the sections that are told by it may be to each other ([`NEAR_FOOT`]).
    fn foot_runs(
        &self,
        out: &Brep,
        k: usize,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let near = NEAR_FOOT * cx.doc.resolution().zone().mm();
        let Some(&foot) = self.feet.get(k) else {
            return Ok(false);
        };
        let [a, b] = self.picks.map(|p| p.half);
        let mut runs = [false; 2];
        for e in out.edges() {
            m.pay(1, cx)?;
            let Some(hull) = hull_of(e, m, cx)? else {
                continue;
            };
            let at = hull.iter().map(|p| self.place(*p));
            let (mut low, mut high, mut on) = (f64::INFINITY, f64::NEG_INFINITY, true);
            for (p, z) in at {
                (low, high) = (low.min(z), high.max(z));
                on &= p.distance(foot) <= near;
            }
            if on {
                for (run, mid) in runs.iter_mut().zip([-a, self.long + b]) {
                    *run |= low < mid && mid < high;
                }
            }
        }
        Ok(runs == [true; 2])
    }

    /// `p` across the edge, and along it.
    fn place(&self, p: Point3) -> (Point2, f64) {
        let v = p - self.frame.origin();
        let [x, y, z] = [self.frame.x(), self.frame.y(), self.frame.z()].map(|d| v.dot(d.into()));
        (Point2::new(x, y), z)
    }

    /// Whether `out` has anything in the prism's section in the middle of each pick, as [`Self::meets`].
    fn on_picks(
        &self,
        out: &Brep,
        in_by: f64,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<[bool; 2]>, InsertError> {
        let [a, b] = self.picks.map(|p| p.half);
        let first = self.stands(out, in_by, [-a * (1.0 + SLAB), -a], m, cx)?;
        let Some(first) = first else {
            return Ok(None);
        };
        let span = [b, b * (1.0 + SLAB)].map(|z| self.long + z);
        Ok(self.stands(out, in_by, span, m, cx)?.map(|x| [first, x]))
    }

    /// Whether anything of `out` stands in the prism over `span` of the edge: read `in_by` inside its sides
    /// by a Boolean, and nearer to them, where that one does not tell, by the edges of `out` ([`Self::edges_in`]).
    fn stands(
        &self,
        out: &Brep,
        in_by: f64,
        span: [f64; 2],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        match self.meets(out, in_by, span, m, cx)? {
            Some(false) => self.edges_in(out, span, m, cx),
            met => Ok(met),
        }
    }

    /// Whether an edge of `out` has a point in the section over `span`, the edge's two faces included and the
    /// resolution clear of the chord or the arc. What is left beside a foot of the blend, or along it, has an
    /// edge on that face or on the wall it ends on. Each curve is enclosed piece by piece, so `Some(false)` is
    /// of every point of every edge; `None` where a piece of no length to speak of is still on the limit. Not
    /// read for a section that is only known by its tangents: `Some(false)`.
    // perf: PF14011: every edge of the result once, and each that passes near the blend between the picks in
    // pieces as short as the root of the resolution times the size
    fn edges_in(
        &self,
        out: &Brep,
        span: [f64; 2],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<bool>, InsertError> {
        let clear = cx.doc.resolution().zone().mm();
        let limits = match self.limits(span, clear) {
            Some(l) => l,
            None if matches!(self.shape, Shape::Tangents { .. }) => return Ok(Some(false)),
            None => return Ok(None),
        };
        let mut told = Some(false);
        for e in out.edges() {
            m.pay(1, cx)?;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let mut open = vec![[interval.min(), interval.max()]];
            while let Some([a, b]) = open.pop() {
                let spans = curve.spans_over(a, b) as u64;
                m.pay(scx_curve::enclosure_units(curve).saturating_mul(spans), cx)?;
                match self.piece_in(curve, [a, b], &limits, clear) {
                    Piece::Clear => {}
                    Piece::In => return Ok(Some(true)),
                    Piece::Untold => told = None,
                    Piece::Open(mid) => open.extend([[a, mid], [mid, b]]),
                }
            }
        }
        Ok(told)
    }

    /// Where the piece of `curve` over `[a, b]` lies against `limits`: outside of one of them over its whole
    /// length, inside all of them in its middle, or neither.
    fn piece_in(&self, curve: &Curve, [a, b]: [f64; 2], limits: &[Limit], clear: f64) -> Piece {
        let mid = a + 0.5 * (b - a);
        let jet = curve.enclose_derivs_over::<1>(Ivl::new(a, b));
        let (over, way) = (self.seen(jet.point), self.turned(jet.d[0]));
        let at = self.seen(curve.point_over(Ivl::from(mid)));
        // from the middle as it is rounded, which may be nearer to one end, or that end itself
        let step = Ivl::new(a, b) - Ivl::from(mid);
        let mut inside = true;
        for l in limits {
            let here = l.value(at);
            // by the mean value: what the limit is in the middle, and how fast it changes
            let whole = here + l.rate(over, way) * step;
            if l.value(over).hi < 0.0 || whole.hi < 0.0 {
                return Piece::Clear;
            }
            inside &= here.lo >= 0.0;
        }
        if inside {
            return Piece::In;
        }
        let small = over.iter().all(|x| x.hi - x.lo <= FIND * clear);
        if small || !(a < mid && mid < b) {
            return Piece::Untold;
        }
        Piece::Open(mid)
    }

    /// `p` in the prism's frame.
    fn seen(&self, p: Point3<Ivl>) -> [Ivl; 3] {
        let o = self.frame.origin();
        self.turned(Vec3::new(
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        ))
    }

    /// `v` along the axes of the prism's frame.
    fn turned(&self, v: Vec3<Ivl>) -> [Ivl; 3] {
        let [x, y, z] = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        [x, y, z].map(|d| v.x * Ivl::from(d.x) + v.y * Ivl::from(d.y) + v.z * Ivl::from(d.z))
    }

    /// What bounds the section over `span`, for [`Self::edges_in`].
    fn limits(&self, span: [f64; 2], clear: f64) -> Option<Vec<Limit>> {
        let c = Point2::ORIGIN;
        let [a, b] = self.feet;
        let flat = |n: Vec2, from: Point2, by: f64| Limit::Flat {
            n: [n.x, n.y, 0.0],
            from: n.dot(from - c) + by,
        };
        let mut out = vec![
            Limit::Flat {
                n: [0.0, 0.0, 1.0],
                from: span[0],
            },
            Limit::Flat {
                n: [0.0, 0.0, -1.0],
                from: -span[1],
            },
        ];
        for s in self.sides {
            out.push(match s.round {
                None => flat(-s.out, c, -clear),
                Some((at, r)) => Limit::Round {
                    at,
                    r,
                    outside: (at - c).dot(s.out) >= 0.0,
                    by: -clear,
                },
            });
        }
        match self.shape {
            Shape::Tangents { .. } => return None,
            Shape::Chord => {
                let m = Vec2::from((b - a).normalized()?);
                let m = Vec2::new(-m.y, m.x);
                out.push(flat(if (c - a).dot(m) < 0.0 { -m } else { m }, a, clear));
            }
            Shape::Arc { r, o } => {
                out.push(Limit::Round {
                    at: o,
                    r,
                    outside: true,
                    by: clear,
                });
                // between the radii to the two feet
                for (foot, turn) in [(a, 1.0), (b, -1.0)] {
                    let d = Vec2::from((foot - o).normalized()?) * turn;
                    out.push(flat(Vec2::new(d.y, -d.x), o, 0.0));
                }
            }
        }
        if let Some((k, far)) = self.cut {
            let d = Vec2::from((*self.feet.get(k)? - c).normalized()?);
            out.push(flat(-d, c + d * far, clear));
        }
        Some(out)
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

/// Points whose hull holds the edge `e`; `None` where it has no curve or no hull.
fn hull_of(
    e: scx_brep::Edge<'_>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Point3>>, InsertError> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let (a, b) = (interval.min(), interval.max());
    let spans = curve.spans_over(a, b) as u64;
    m.pay(scx_curve::enclosure_units(curve).saturating_mul(spans), cx)?;
    Ok(curve.hull_points(a, b).map(|h| h.0))
}

/// A piece of an edge against a region's [`Limit`]s ([`Lens::piece_in`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Piece {
    /// No point of it is in the region.
    Clear,
    /// Its middle is.
    In,
    /// Not told, and too short to halve.
    Untold,
    /// To be halved here.
    Open(f64),
}

/// A side of a region across the edge, its value zero on it and above inside ([`Lens::limits`]).
enum Limit {
    /// `n . p - from`.
    Flat { n: [f64; 3], from: f64 },
    /// How far outside of the circle, or inside of it, less `by`.
    Round {
        at: Point2,
        r: f64,
        outside: bool,
        by: f64,
    },
}

impl Limit {
    fn value(&self, [x, y, z]: [Ivl; 3]) -> Ivl {
        match *self {
            Self::Flat { n: [a, b, c], from } => {
                x * Ivl::from(a) + y * Ivl::from(b) + z * Ivl::from(c) - Ivl::from(from)
            }
            Self::Round { at, r, outside, by } => {
                let (x, y) = (x - Ivl::from(at.x), y - Ivl::from(at.y));
                let off = (x.square() + y.square()).sqrt() - Ivl::from(r);
                (if outside { off } else { Ivl::from(0.0) - off }) - Ivl::from(by)
            }
        }
    }

    /// How fast the value changes at the places `p` on the way `v`.
    fn rate(&self, p: [Ivl; 3], v: [Ivl; 3]) -> Ivl {
        match *self {
            Self::Flat { n, .. } => Self::Flat { n, from: 0.0 }.value(v),
            Self::Round { at, outside, .. } => {
                let (x, y) = (p[0] - Ivl::from(at.x), p[1] - Ivl::from(at.y));
                let far = (x.square() + y.square()).sqrt();
                if far.lo <= 0.0 {
                    return Ivl::whole();
                }
                let rate = (x * v[0] + y * v[1]) / far;
                if outside { rate } else { Ivl::from(0.0) - rate }
            }
        }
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
            let half = |e: EdgeId, half: f64| Pick { edge: e, half };
            let picks = [
                half(a.edge, pa.distance(a.at)),
                half(b.edge, pb.distance(b.at)),
            ];
            let Some(lens) = Lens::of(([n0, n1], [q0, q1]), to, picks, (&size, section, reach))
            else {
                continue;
            };
            if lens.left_in(body, out, m, cx)?.unwrap_or(true) {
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;

    /// A line over two neighbouring floats, its middle one of them. It runs from `z = -0.0003` to `0.0001`, or
    /// back, and the prism begins at 0: its last quarter is in it, and it is never taken to be clear.
    #[test]
    fn a_piece_whose_middle_rounds_to_its_end_keeps_the_other_end() {
        let plane = |n: Vec3| Quadric::Plane {
            origin: Point3::ORIGIN,
            normal: n,
        };
        let out = [Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)];
        let up = Vec3::new(0.0, 0.0, 1.0);
        let pick = Pick {
            edge: EdgeId::from_raw(0),
            half: 1.0,
        };
        let size = Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0001)));
        let lens = Lens::of(
            (out, out.map(plane)),
            (Point3::ORIGIN, up, Point3::ORIGIN + up),
            [pick; 2],
            (&size, Section::Chord, 1.0001),
        )
        .unwrap();
        let clear = 1e-5;
        let limits = lens.limits([0.0, 1.0], clear).unwrap();
        let far = 1_099_511_627_776.0_f64; // 2^40
        // the middle rounds to the even one of the two, so to either end
        for a in [1.0_f64, 1.0_f64.next_up(), far, far.next_up()] {
            let b = a.next_up();
            for z in [[-0.0003, 0.0001], [0.0001, -0.0003], [-0.0003, -0.0001]] {
                let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
                let poles = z.map(|z| [0.5, 0.5, z]).to_vec();
                let line = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
                let got = lens.piece_in(&line, [a, b], &limits, clear);
                let enters = z.iter().any(|z| *z > 0.0);
                assert_eq!(got == Piece::Clear, !enters, "{a} {z:?}: {got:?}");
                assert!(!matches!(got, Piece::Open(_)), "{a} {z:?}: {got:?}");
            }
        }
    }
}
