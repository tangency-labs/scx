// Written for solidcorex. Apache-2.0.
//! [`chamfer_shape`]: whether a face has the shape of a chamfer, read from the body as it stands
//! (row `PF13486`, rulings D214 and D216). Who made the face, and how, is not asked.
//!
//! **The shape.** One strip between two faces that would meet in a sharp edge if carried on. In sections
//! square to that virtual edge the strip's setback on each of the two is positive and the same all
//! along the run, its section is straight, and it is narrow against both. The two setbacks need not
//! be equal (1 x 2), and each stays with its own face.
//!
//! **How it is read.**
//! 1. Faces split without need are joined first ([`faces_on_one_surface`]): the pieces of the strip, and
//!    those of each face beside it. Two pieces beside the strip that share no edge are one face too where
//!    they lie on one surface.
//! 2. Every two faces beside the strip are a candidate pair. At places along the edge each shares with
//!    the strip, the point of the virtual edge is found whose section holds that place, on the two surfaces
//!    carried on ([`Work::corner`]). Its distance is the setback there. At the strip's ends the distances
//!    run from nothing to the strip's length, so an end is no side of it. A hole or a slot only
//!    takes away places.
//! 3. The pair must be the only one.
//! 4. Width of a face: from the strip's edge along the section to where the face first ends, the
//!    median over the run. A hole or slot that meets less than half of the run does not count. One
//!    that runs all along does: what is left beside the strip is a narrow land.
//! 5. Where one of the two faces is itself cut off a corner together with the strip, the two are side by
//!    side ([`Unclear::SideBySide`]), whichever of them is asked.
//!
//! Analytic faces and their spline copies are read alike: a net that is proved to be an analytic surface
//! is read as that one ([`FaceSurface::recognized`](crate::FaceSurface::recognized)), any other is carried
//! on by its own continuation, and a procedural surface is read on its net.
//!
//! **What is proved.** Between planes along straight edges a setback is linear along the edge, and both
//! ends are read. Everything else is read at places ([`ChamferShape::sampled`]).
//!
//! The work is a unit for every edge, place and foot read, paid before it is read. It grows with the
//! edges of the faces beside the strip, and with the square of the number of those faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, extend_by_margin};

use crate::error::BodyqError;
use crate::face_surface::face_surface;
use crate::geom::ABOVE;
use crate::one_surface::{face_covers, faces_on_one_surface};

/// A strip is narrow against a face beside it where it is at most this part of that face's width.
pub const NARROW: f64 = 0.5;
/// A strip's section may bow by this part of its width and still be straight.
const BOW: f64 = 1e-3;
/// Two setbacks along the run are the same within this part of them ([`SAME_SIZE`](crate::SAME_SIZE), as
/// a radius is). A chamfer that runs on past the end of a face it was made on, into the next one's, leaves the
/// exact setback by some 1e-5 of it there.
const SAME: f64 = crate::SAME_SIZE;
/// A setback is known where its error bound is at most this part of it.
const KNOWN: f64 = 0.02;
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
    /// How wide it is beside the strip (module docs, 4).
    pub width: Length,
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
    /// Whether the setbacks are read at places alone (module docs).
    pub sampled: bool,
}

/// Why a strip that could be a chamfer is not read as one.
#[derive(Debug, Clone, PartialEq)]
pub enum Unclear {
    /// More than one pair of faces beside it would do.
    Pairs(Vec<[FaceId; 2]>),
    /// It and this face beside it cut off one corner together.
    SideBySide(FaceId),
    /// Narrower than both faces but not narrow against this one ([`NARROW`]).
    Wide(FaceId),
}

/// What a face is, by its shape ([`chamfer_shape`]).
#[derive(Debug, Clone, PartialEq)]
pub enum StripShape {
    /// A chamfer.
    Chamfer(ChamferShape),
    /// It could be one, and why it is not taken for one.
    Unclear(Unclear),
    /// Not a chamfer.
    Other,
}

/// A curve edge, and points along it dense enough to bracket where a plane cuts it.
struct Rim<'b> {
    curve: &'b Curve,
    points: Vec<(f64, Point3)>,
}

/// A place on an edge between the strip and a face beside it.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    /// The unit direction into the face, square to the edge.
    into: Vec3,
    /// The length of edge it stands for; 0 at an edge's ends.
    weight: f64,
}

/// A place, and the normal of the section through it.
type Section = (Place, Vec3);

/// A face beside the strip, its pieces joined.
struct Side<'b> {
    /// The least id of its faces: the name that no order of reading changes.
    name: FaceId,
    faces: Vec<FaceId>,
    surface: Surface,
    over: Extent2d,
    rails: Vec<Rim<'b>>,
    places: Vec<Place>,
}

/// Where a pair's sections lie, and what they read.
struct Fit {
    setbacks: [f64; 2],
    width: f64,
    /// For each side and each of its places with a weight: the place, and the section's normal.
    sections: [Vec<Section>; 2],
}

struct Work<'a> {
    body: &'a Brep,
    approx: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// Whether face `face` of `body` has the shape of a chamfer (module docs), and between which faces.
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
    let approx = body.resolution().approx().mm();
    let mut w = Work {
        body,
        approx,
        budget,
        stop,
    };
    let strip = w.joined(face)?;
    let sides = w.beside(&strip, &BTreeSet::new())?;
    let mut fits: Vec<(usize, usize, Fit)> = Vec::new();
    for (i, a) in sides.iter().enumerate() {
        for (j, b) in sides.iter().enumerate().skip(i + 1) {
            if let Some(fit) = w.corner(a, b)?
                && w.straight(face, a, b, &fit)?
            {
                fits.push((i, j, fit));
            }
        }
    }
    let mut read = Vec::new();
    for (i, j, fit) in fits {
        let (Some(a), Some(b)) = (sides.get(i), sides.get(j)) else {
            continue;
        };
        let widths = [w.width(a, &fit.sections[0])?, w.width(b, &fit.sections[1])?];
        read.push((a, b, fit, widths));
    }
    if read.len() > 1 {
        let close = read
            .iter()
            .any(|(.., fit, widths)| widths.iter().all(|&x| fit.width < x));
        let pairs = read.iter().map(|(a, b, ..)| [a.name, b.name]).collect();
        return Ok(if close {
            StripShape::Unclear(Unclear::Pairs(pairs))
        } else {
            StripShape::Other
        });
    }
    let Some((a, b, fit, widths)) = read.pop() else {
        return Ok(StripShape::Other);
    };
    for (near, far, near_width, far_width, section) in [
        (a, b, widths[0], widths[1], &fit.sections[1]),
        (b, a, widths[1], widths[0], &fit.sections[0]),
    ] {
        if near_width < far_width && w.side_by_side(&strip, near, far, section)? {
            return Ok(StripShape::Unclear(Unclear::SideBySide(near.name)));
        }
    }
    let (narrowest, least) = if widths[0] <= widths[1] {
        (a, widths[0])
    } else {
        (b, widths[1])
    };
    if fit.width >= least {
        return Ok(StripShape::Other);
    }
    if fit.width > NARROW * least {
        return Ok(StripShape::Unclear(Unclear::Wide(narrowest.name)));
    }
    let sampled = !(flat(a) && flat(b));
    let side = |s: &Side<'_>, k: usize| ChamferSide {
        faces: s.faces.clone(),
        setback: Length::from_mm(fit.setbacks.get(k).copied().unwrap_or(0.0)),
        width: Length::from_mm(widths.get(k).copied().unwrap_or(0.0)),
    };
    let mut sides = [side(a, 0), side(b, 1)];
    if b.name < a.name {
        sides.reverse();
    }
    Ok(StripShape::Chamfer(ChamferShape {
        strip,
        sides,
        width: Length::from_mm(fit.width),
        sampled,
    }))
}

/// A plane met by the strip along lines alone.
fn flat(s: &Side<'_>) -> bool {
    matches!(s.surface, Surface::Plane(_))
        && s.rails.iter().all(|r| matches!(r.curve, Curve::Line(_)))
}

impl<'a> Work<'a> {
    fn pay(&mut self, units: usize) -> Result<(), BodyqError> {
        self.stop.check()?;
        Ok(self.budget.charge(units as u64)?)
    }

    /// `face` and the faces it is split from.
    fn joined(&mut self, face: FaceId) -> Result<Vec<FaceId>, BodyqError> {
        self.pay(1)?;
        Ok(faces_on_one_surface(self.body, &[face], &[], self.budget, self.stop)?.faces)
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

    /// The faces beside `strip`, each joined with its pieces, without those of `but`.
    fn beside(
        &mut self,
        strip: &[FaceId],
        but: &BTreeSet<FaceId>,
    ) -> Result<Vec<Side<'a>>, BodyqError> {
        let mut sides: Vec<Side<'a>> = Vec::new();
        let mut known: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (edge, _, other) in self.outline(strip)? {
            if but.contains(&other) {
                continue;
            }
            let Some((rail, places)) = self.rail(edge, other)? else {
                continue;
            };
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
                s.places.extend(places);
                continue;
            }
            let (surface, over) = self.surface(other)?;
            let faces = self.joined(other)?;
            known.extend(faces.iter().map(|&f| (f, sides.len())));
            sides.push(Side {
                name: faces.iter().copied().fold(other, FaceId::min),
                faces,
                surface,
                over,
                rails: vec![rail],
                places,
            });
        }
        Ok(sides)
    }

    /// Whether `other`, met along `rail`, lies on the surface of `side`.
    fn same(&mut self, side: &Side<'a>, other: FaceId, rail: &Rim<'_>) -> Result<bool, BodyqError> {
        for &(_, p) in &rail.points {
            let Some((q, _)) = self.foot(&side.surface, None, p)? else {
                return Ok(false);
            };
            if q.distance(p) > self.approx {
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
    fn surface(&mut self, face: FaceId) -> Result<(Surface, Extent2d), BodyqError> {
        let read = face_surface(self.body, face)?;
        let own = read.surface();
        if matches!(own, Surface::Nurbs(_) | Surface::Procedural(_)) {
            self.pay(1)?;
            let within = Accuracy::new(Length::from_mm(self.approx));
            if let Some(within) = within
                && let Some(found) = read.recognized(within, self.budget, self.stop)?
            {
                return Ok((found.surface, read.domain()));
            }
        }
        Ok((drawn(own), read.domain()))
    }

    /// The edge as a [`Rim`]; `None` for one collapsed to a point.
    fn rim(&mut self, edge: EdgeId) -> Result<Option<Rim<'a>>, BodyqError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(edge).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let n = steps(curve, interval);
        self.pay(n + 1)?;
        let points = (0..=n)
            .map(|k| {
                let t = within(interval, k as f64 / n as f64);
                (t, curve.point(t))
            })
            .collect();
        Ok(Some(Rim { curve, points }))
    }

    /// An edge between the strip and `face`, with the places read on it.
    fn rail(
        &mut self,
        edge: EdgeId,
        face: FaceId,
    ) -> Result<Option<(Rim<'a>, Vec<Place>)>, BodyqError> {
        let Some(rim) = self.rim(edge)? else {
            return Ok(None);
        };
        let (Some(e), Some(f)) = (self.body.edge(edge), self.body.face(face)) else {
            return Ok(None);
        };
        let Some(fin) = e.fins().find(|n| n.face == face) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        let inner = match curve {
            Curve::Line(_) => PLACES,
            _ => (4 * PLACES).max(steps(curve, interval) / 2),
        };
        let length: f64 = rim
            .points
            .windows(2)
            .map(|p| match p {
                [(_, a), (_, b)] => a.distance(*b),
                _ => 0.0,
            })
            .sum();
        let weight = length / inner as f64;
        let spots = core::iter::once((0.0, 0.0))
            .chain((0..inner).map(|k| ((k as f64 + 0.5) / inner as f64, weight)))
            .chain(core::iter::once((1.0, 0.0)));
        let mut places = Vec::new();
        let mut near = None;
        for (s, weight) in spots {
            let jet = curve.jet::<1>(within(interval, s), Approach::Above);
            let Some((_, uv)) = self.foot(f.surface(), near, jet.point)? else {
                continue;
            };
            near = Some(uv);
            let run = if fin.sense == Sense::Forward {
                jet.d[0]
            } else {
                -jet.d[0]
            };
            let Some(n) = f.surface().normal(uv, ABOVE) else {
                continue;
            };
            if let Some((_, into)) = n.as_vec().cross(run).length_and_unit() {
                places.push(Place {
                    at: jet.point,
                    into: into.as_vec(),
                    weight,
                });
            }
        }
        Ok(Some((rim, places)))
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
    fn corner(&mut self, a: &Side<'_>, b: &Side<'_>) -> Result<Option<Fit>, BodyqError> {
        let (on_a, on_b) = (self.carried(a, b)?, self.carried(b, a)?);
        let Some((sa, first)) = self.setback(&a.places, &on_a, &on_b)? else {
            return Ok(None);
        };
        let Some((sb, second)) = self.setback(&b.places, &on_b, &on_a)? else {
            return Ok(None);
        };
        let mut widths = Vec::new();
        for &(place, along) in &first {
            self.pay(count(&b.rails))?;
            let over = nearest(b, place.at, along);
            widths.extend(over.map(|q| (place.at.distance(q), place.weight)));
        }
        // no section meets both edges: they do not run beside each other
        let Some(width) = median(widths) else {
            return Ok(None);
        };
        Ok(Some(Fit {
            setbacks: [sa, sb],
            width,
            sections: [first, second],
        }))
    }

    /// The surface of `a`, carried on far enough to meet `b`'s where it is a net.
    fn carried(&mut self, a: &Side<'_>, b: &Side<'_>) -> Result<Surface, BodyqError> {
        let Surface::Nurbs(net) = &a.surface else {
            return Ok(a.surface.clone());
        };
        let Some(from) = a.places.iter().find(|p| p.weight > 0.0) else {
            return Ok(a.surface.clone());
        };
        let points = || b.rails.iter().flat_map(|r| &r.points);
        self.pay(points().count())?;
        let gap = points()
            .map(|(_, q)| q.distance(from.at))
            .fold(f64::INFINITY, f64::min);
        // the continuation writes the net's points again, at most twice for each of the four sides
        self.pay(8 * net.points().points().len())?;
        Ok(if gap.is_finite() {
            extend_by_margin(&a.surface, a.over, 4.0 * gap).0
        } else {
            a.surface.clone()
        })
    }

    /// The one setback of `places` on `own` from where it meets `other`, and the sections.
    fn setback(
        &mut self,
        places: &[Place],
        own: &Surface,
        other: &Surface,
    ) -> Result<Option<(f64, Vec<Section>)>, BodyqError> {
        let (mut least, mut most, mut error) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        let (mut sections, mut all) = (Vec::new(), Vec::new());
        for &place in places {
            let Some((v, along, sin)) = self.meet(own, other, place.at)? else {
                return Ok(None);
            };
            let back = place.at - v;
            let d = back.length();
            // the face lies on the far side of its edge from the corner
            if back.dot(place.into) <= 0.5 * d {
                return Ok(None);
            }
            (least, most) = (least.min(d), most.max(d));
            error = error.max(2.0 * self.approx * (1.0 + 1.0 / sin));
            if most - least > (2.0 * error).max(SAME * least) || error > KNOWN * least {
                return Ok(None);
            }
            if place.weight > 0.0 {
                sections.push((place, along));
                all.push((d, place.weight));
            }
        }
        Ok(median(all).map(|d| (d, sections)))
    }

    /// Whether the strip's section is a straight line: the middle between its two edges is on it.
    fn straight(
        &mut self,
        face: FaceId,
        a: &Side<'_>,
        b: &Side<'_>,
        fit: &Fit,
    ) -> Result<bool, BodyqError> {
        let Some(strip) = self.body.face(face).map(|f| drawn(f.surface())) else {
            return Ok(false);
        };
        for (to, sections) in [(b, &fit.sections[0]), (a, &fit.sections[1])] {
            for &(place, along) in sections {
                self.pay(count(&to.rails))?;
                let Some(q) = nearest(to, place.at, along) else {
                    continue;
                };
                let mid = place.at + (q - place.at) * 0.5;
                let Some((on, _)) = self.foot(&strip, None, mid)? else {
                    return Ok(false);
                };
                if on.distance(mid) > (BOW * fit.width).max(2.0 * self.approx) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The width of `side` beside the strip (module docs, 4).
    fn width(&mut self, side: &Side<'_>, sections: &[Section]) -> Result<f64, BodyqError> {
        let mut rims = Vec::new();
        for (edge, ..) in self.outline(&side.faces)? {
            rims.extend(self.rim(edge)?);
        }
        let mut widths = Vec::new();
        for &(place, along) in sections {
            self.pay(count(&rims))?;
            let mut found: Vec<Point3> = rims
                .iter()
                .flat_map(|r| r.cuts(place.at, along))
                .filter(|&q| (q - place.at).dot(place.into) > self.approx)
                .collect();
            found.sort_by(|p, q| place.at.distance(*p).total_cmp(&place.at.distance(*q)));
            let mut wide = None;
            for q in found {
                let mid = place.at + (q - place.at) * 0.5;
                let d = place.at.distance(q);
                if let Some((on, _)) = self.foot(&side.surface, None, mid)?
                    && on.distance(mid) <= ALONG * d
                {
                    wide = Some(d);
                    break;
                }
            }
            // a face that closes on itself ends nowhere: as far as its edges reach
            let all = || rims.iter().flat_map(|r| &r.points);
            let wide = if let Some(d) = wide {
                d
            } else {
                self.pay(all().count())?;
                all().map(|(_, q)| q.distance(place.at)).fold(0.0, f64::max)
            };
            widths.push((wide, place.weight));
        }
        Ok(median(widths).unwrap_or(0.0))
    }

    /// Whether `near`, beside the strip, and the strip are two strips on one corner, that of `far` and a
    /// face behind `near` (module docs, 5). `sections` are those of the strip at `far`.
    fn side_by_side(
        &mut self,
        strip: &[FaceId],
        near: &Side<'_>,
        far: &Side<'a>,
        sections: &[Section],
    ) -> Result<bool, BodyqError> {
        let but: BTreeSet<FaceId> = strip.iter().chain(&far.faces).copied().collect();
        for behind in self.beside(&near.faces, &but)? {
            let Some(fit) = self.corner(far, &behind)? else {
                continue;
            };
            let widths = [
                self.width(far, sections)?,
                self.width(&behind, &fit.sections[1])?,
            ];
            if widths.iter().all(|&x| fit.width <= NARROW * x) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

impl Rim<'_> {
    /// Where the plane through `p` square to `along` cuts the edge.
    fn cuts(&self, p: Point3, along: Vec3) -> Vec<Point3> {
        let height = |q: Point3| along.dot(q - p);
        let mut out = Vec::new();
        for pair in self.points.windows(2) {
            let [(t0, a), (t1, b)] = pair else { continue };
            let (ha, hb) = (height(*a), height(*b));
            if (ha > 0.0) == (hb > 0.0) {
                continue;
            }
            if matches!(self.curve, Curve::Line(_)) {
                out.push(*a + (*b - *a) * (ha / (ha - hb)));
                continue;
            }
            let (mut lo, mut hi) = (*t0, *t1);
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                if (height(self.curve.point(mid)) > 0.0) == (ha > 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(self.curve.point(0.5 * (lo + hi)));
        }
        out
    }
}

/// The points of `rims`, each read once for every section.
fn count(rims: &[Rim<'_>]) -> usize {
    rims.iter().map(|r| r.points.len()).sum()
}

/// The point of `side`'s edges with the strip nearest `p` in its section.
fn nearest(side: &Side<'_>, p: Point3, along: Vec3) -> Option<Point3> {
    side.rails
        .iter()
        .flat_map(|r| r.cuts(p, along))
        .min_by(|a, b| a.distance(p).total_cmp(&b.distance(p)))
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
        Surface::Procedural(p) => Surface::Nurbs(std::sync::Arc::clone(p.shared_net())),
        _ => s.clone(),
    }
}

/// Into how many pieces a curve is read.
fn steps(curve: &Curve, interval: &Extent1d) -> usize {
    match curve {
        Curve::Line(_) => 1,
        Curve::Nurbs(n) => {
            let spans = n.knots().windows(2).filter(
                |k| matches!(k, [a, b] if a < b && *b > interval.min() && *a < interval.max()),
            );
            (4 * spans.count()).max(PLACES)
        }
        _ => PLACES,
    }
}

/// The parameter `s` (0 to 1) of the way along `interval`.
fn within(interval: &Extent1d, s: f64) -> f64 {
    interval.min() * (1.0 - s) + interval.max() * s
}
