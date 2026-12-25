// Written for solidcorex. Apache-2.0.
//! Two faces on one sphere, whatever frame each is stored in (row PF7867): whether the two are
//! one surface ([`one_sphere`]) and the region they share ([`sphere_region`]).
//!
//! The region is outlined by the faces' own edges. It is read in two steps, both on that
//! outline, never on a lattice:
//!
//! 1. **A place in both.** Beside the middle of each stretch of an edge between two merged
//!    points, a point proved inside both faces ([`Reader::place`]). Any one shows the region.
//! 2. **None there.** Finding no place proves nothing, so the outlines are read against each
//!    other whole: every pair of edges, one of each face, has all its meetings and shared runs
//!    proved ([`together`]). Between them a stretch of an edge is off the other face's outline,
//!    so one proved point tells the side of all of it; along a run the two faces lie on one
//!    side of the outline or on either side of it. Two faces share a region only where some
//!    stretch is inside the other face or some run has both on one side (a region's outline is
//!    made of the two faces' outlines), so with none of either the faces share nothing wider
//!    than the coincidence. Whatever is not decided is refused where it is, never read as none.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, Loop, Use, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_ssi::general::SharedRegion;
use scx_surface::{Sphere, Surface, SurfaceKind};

use crate::contact::farthest;
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::together::{Together, together};

/// The first distance from an edge at which [`Reader::place`] looks for a place in both faces:
/// the radius over this, each later one half the last.
const FIRST: f64 = 4.0;

/// The most places [`sphere_region`] names.
const PLACES: usize = 4;

/// Where along a stretch its side is asked, as fractions of it: the first proved answer is the
/// side of the whole stretch.
const ALONG: [f64; 5] = [0.5, 0.25, 0.75, 0.125, 0.875];

/// The spheres of two faces that are one surface within `reach`, whatever their frames, which
/// the closed forms leave `General` where their axes differ (brep-bench's half-balls: the upper
/// half of a ball united with its half at `x > 0` made about the `x` axis; a capsule less a
/// cavity whose dome was placed about the rod).
///
/// Decided from the definitions alone, as the pin's `balls_agree`: the centres `d` apart and
/// the radii differing by `dr`, the two are one surface within the coincidence where
/// `d + dr <= reach`, as the closed forms read two spheres whose axes agree; their deviation is
/// at most that everywhere. Whatever the faces' trims, such a pair has no curve to trace and
/// never goes on to the general intersector: the region it shares is [`sphere_region`].
pub(crate) fn one_sphere([sa, sb]: [&Surface; 2], reach: f64) -> Option<[&Sphere; 2]> {
    let (Surface::Sphere(ka), Surface::Sphere(kb)) = (sa, sb) else {
        return None;
    };
    let d = (ka.frame().origin() - kb.frame().origin()).length();
    let dr = (ka.radius().mm() - kb.radius().mm()).abs();
    (d + dr <= reach).then_some([ka, kb])
}

/// The region two faces on one sphere ([`one_sphere`]) share, `None` where they are proved to
/// share none wider than the coincidence (module docs). The places named (at most [`PLACES`])
/// place it for the readers that ask at points (the faces' sense, the guard) and decide nothing
/// else. `cuts` gives the parameters of the merged points on an edge of a side.
///
/// # Errors
///
/// [`SsiError::Unresolved`], at the place, where neither a shared region nor its absence is
/// proved; [`BooleanError::Exhausted`]: one unit per point asked, and the curve searches'.
#[allow(clippy::too_many_arguments)]
pub(crate) fn sphere_region(
    ops: Operands<'_>,
    cuts: &dyn Fn(Side, Edge<'_>, &Extent1d) -> Vec<f64>,
    spheres: [&Sphere; 2],
    faces: [Face<'_>; 2],
    boxes: [&Extent2d; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SharedRegion>, BooleanError> {
    let reader = Reader {
        spheres,
        faces,
        boxes,
        reach,
    };
    let [on_a, on_b] = spheres;
    let [fa, fb] = faces;
    let outlines = [outline(fa, on_a), outline(fb, on_b)];
    let mut at: Vec<[Point2; 2]> = Vec::new();
    for ((side, own), other) in Side::BOTH.into_iter().zip(&outlines).zip([1, 0]) {
        for r in own {
            stop.check()?;
            let ts = sorted(cuts(side, r.edge, &r.over), &r.over);
            for (&t0, &t1) in ts.iter().zip(ts.iter().skip(1)) {
                at.extend(reader.place(r.curve, 0.5 * (t0 + t1), other, budget)?);
                if at.len() >= PLACES {
                    at.truncate(PLACES);
                    return Ok(Some(SharedRegion::InBothFaces(at)));
                }
            }
        }
    }
    if !at.is_empty() {
        return Ok(Some(SharedRegion::InBothFaces(at)));
    }
    // perf: every edge of one face against every edge of the other, only for a pair of faces
    // with no place found in both (row PF7867)
    let [of_a, of_b] = &outlines;
    let mut met: Vec<Vec<Together>> = Vec::with_capacity(of_a.len());
    for x in of_a {
        let mut row = Vec::with_capacity(of_b.len());
        for y in of_b {
            stop.check()?;
            let r = ops.coincidence(recorded(x.edge.accuracy()), recorded(y.edge.accuracy()));
            match together([(x.curve, x.over), (y.curve, y.over)], r, budget, stop)? {
                Some(t) => row.push(t),
                None => return Err(reader.unresolved(x.curve.point(x.over.mid()))),
            }
        }
        met.push(row);
    }
    for (i, x) in of_a.iter().enumerate() {
        let row: Vec<(&Rim<'_>, &Together)> =
            of_b.iter().zip(met.get(i).into_iter().flatten()).collect();
        at.extend(reader.read(x, &row, 0, budget)?);
    }
    for (j, y) in of_b.iter().enumerate() {
        let turned: Vec<Together> = met
            .iter()
            .filter_map(|row| row.get(j).map(Together::turned))
            .collect();
        let row: Vec<(&Rim<'_>, &Together)> = of_a.iter().zip(&turned).collect();
        at.extend(reader.read(y, &row, 1, budget)?);
    }
    if of_a.is_empty() && of_b.is_empty() {
        // Two whole spheres: any point is in both, a pole of neither.
        at.extend(reader.anywhere(budget)?);
    }
    at.truncate(PLACES);
    Ok((!at.is_empty()).then_some(SharedRegion::InBothFaces(at)))
}

/// An edge of a face's outline.
struct Rim<'a> {
    edge: Edge<'a>,
    curve: &'a Curve,
    over: Extent1d,
    /// The way each of the face's uses of it runs along the curve with the face on its left as
    /// seen from outside the ball, `1` or `-1`: a seam's two.
    ways: Vec<f64>,
}

/// The edges with a curve in the loops of `face`, on `sphere`, each once.
///
/// A face lies left of its uses as seen along its own normal, which points into the ball on a
/// sphere of reversed sense: a face turned over has its uses turned too, and the same ways here.
fn outline<'a>(face: Face<'a>, sphere: &Sphere) -> Vec<Rim<'a>> {
    let outward = sphere.sense().sign();
    let mut out: Vec<Rim<'_>> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for u in face.loops().flat_map(Loop::uses) {
        let edge = Use::edge(u);
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if seen.insert(edge.id()) {
            out.push(Rim {
                edge,
                curve,
                over: *interval,
                ways: vec![outward * u.sense().sign()],
            });
        } else if let Some(r) = out.iter_mut().find(|r| r.edge.id() == edge.id()) {
            r.ways.push(outward * u.sense().sign());
        }
    }
    out
}

/// `ts` inside `over` and its two ends, ascending.
fn sorted(ts: Vec<f64>, over: &Extent1d) -> Vec<f64> {
    let mut ts: Vec<f64> = ts
        .into_iter()
        .filter(|&t| over.contains_value(t, 0.0))
        .chain([over.min(), over.max()])
        .collect();
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    ts
}

/// Two faces on one sphere, asked at points.
struct Reader<'a> {
    spheres: [&'a Sphere; 2],
    faces: [Face<'a>; 2],
    boxes: [&'a Extent2d; 2],
    reach: f64,
}

impl Reader<'_> {
    /// The foot of `q` on the sphere of face `k`, and the side of the face it is on.
    fn side(&self, k: usize, q: Point3, budget: &mut Budget) -> Result<Foot, BooleanError> {
        budget.charge(1)?;
        let (Some(s), Some(f), Some(over)) =
            (self.spheres.get(k), self.faces.get(k), self.boxes.get(k))
        else {
            return Ok((Point2::new(0.0, 0.0), None));
        };
        Ok(match s.invert(q, Some(over)) {
            Inversion::Inside(foot) => (foot.at, f.contains_uv(foot.at)),
            Inversion::Outside(foot) => (foot.at, Some(UvSide::Outside)),
        })
    }

    /// `q`'s feet on both faces, where it is proved inside both.
    fn both(&self, q: Point3, budget: &mut Budget) -> Result<Option<[Point2; 2]>, BooleanError> {
        let (a, in_a) = self.side(0, q, budget)?;
        if in_a != Some(UvSide::Inside) {
            return Ok(None);
        }
        let (b, in_b) = self.side(1, q, budget)?;
        Ok((in_b == Some(UvSide::Inside)).then_some([a, b]))
    }

    /// A place proved inside both faces beside `curve`'s point at `t`, an edge of the one that
    /// is not `other`: on either side of it, `radius / 4` off, `/ 8`, ..., while more than half
    /// the coincidence off, so any region wider than the coincidence there holds one. None is
    /// looked for where the point itself is proved outside `other`; no answer proves nothing.
    fn place(
        &self,
        curve: &Curve,
        t: f64,
        other: usize,
        budget: &mut Budget,
    ) -> Result<Option<[Point2; 2]>, BooleanError> {
        let p = curve.point(t);
        if self.side(other, p, budget)?.1 == Some(UvSide::Outside) {
            return Ok(None);
        }
        let Some(along) = curve.tangent_dir(t, Approach::Above) else {
            return Ok(None);
        };
        let [k, _] = self.spheres;
        let r = k.radius().mm();
        let off = (p - k.frame().origin()).cross(along.as_vec()) * (1.0 / r);
        let mut h = r / FIRST;
        while h > 0.5 * self.reach {
            for sign in [1.0, -1.0] {
                if let Some(uv) = self.both(p + off * (sign * h), budget)? {
                    return Ok(Some(uv));
                }
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The places in both faces beside the edge `x` of face `own`, whose meetings with every
    /// edge of the other face are `met`, all of them (module docs, step 2). Empty where every
    /// stretch of it is proved outside the other face or runs along its outline with the two
    /// faces on either side. A stretch within the coincidence of one of its own ends is a point.
    fn read(
        &self,
        x: &Rim<'_>,
        met: &[(&Rim<'_>, &Together)],
        own: usize,
        budget: &mut Budget,
    ) -> Result<Vec<[Point2; 2]>, BooleanError> {
        let other = 1 - own;
        let ts = met
            .iter()
            .flat_map(|(_, m)| {
                let ends = m.stretches().flat_map(|x| {
                    let [t, _] = x.over;
                    [t.min(), t.max()]
                });
                m.points.iter().map(|[t, _]| *t).chain(ends)
            })
            .collect();
        let ts = sorted(ts, &x.over);
        let mut out = Vec::new();
        for (&t0, &t1) in ts.iter().zip(ts.iter().skip(1)) {
            let Some(over) = Extent1d::new(t0, t1) else {
                continue;
            };
            if [t0, t1]
                .into_iter()
                .any(|t| farthest(x.curve, over, x.curve.point(t)) <= self.reach)
            {
                continue;
            }
            let mid = over.mid();
            let mut runs = met
                .iter()
                .flat_map(|(y, m)| m.stretches().map(move |r| (*y, r)))
                .filter(|(_, r)| r.over[0].contains_value(mid, 0.0))
                .peekable();
            let shared = if runs.peek().is_none() {
                self.stretch(x.curve, over, other, budget)?
            } else {
                runs.any(|(y, r)| one_side(x, y, r.reversed)).then_some(mid)
            };
            let Some(t) = shared else { continue };
            match self.place(x.curve, t, other, budget)? {
                Some(uv) => out.push(uv),
                None => return Err(self.unresolved(x.curve.point(t))),
            }
        }
        Ok(out)
    }

    /// Where the stretch `over` of an edge, nowhere on the outline of the face `other` but at
    /// its ends, is proved inside that face; `None` where it is proved outside.
    fn stretch(
        &self,
        curve: &Curve,
        over: Extent1d,
        other: usize,
        budget: &mut Budget,
    ) -> Result<Option<f64>, BooleanError> {
        for f in ALONG {
            let t = over.min() + (over.max() - over.min()) * f;
            match self.side(other, curve.point(t), budget)?.1 {
                Some(UvSide::Inside) => return Ok(Some(t)),
                Some(UvSide::Outside) => return Ok(None),
                Some(UvSide::Near) | None => {}
            }
        }
        Err(self.unresolved(curve.point(over.mid())))
    }

    /// A place in both of two faces with no edges.
    fn anywhere(&self, budget: &mut Budget) -> Result<Option<[Point2; 2]>, BooleanError> {
        let [k, _] = self.spheres;
        let (c, r) = (k.frame().origin(), k.radius().mm());
        for d in [
            Vec3::new(0.48, 0.6, 0.64),
            Vec3::new(-0.64, 0.48, -0.6),
            Vec3::new(0.6, -0.64, 0.48),
        ] {
            if let Some(uv) = self.both(c + d * r, budget)? {
                return Ok(Some(uv));
            }
        }
        Err(self.unresolved(c + Vec3::new(r, 0.0, 0.0)))
    }

    /// The refusal at `p`, where the two faces are not proved to share a region or none.
    fn unresolved(&self, p: Point3) -> BooleanError {
        let [a, b] = self.faces;
        BooleanError::of_ssi(
            SsiError::Unresolved {
                at: p,
                size: Length::from_mm(self.reach),
            },
            a.id(),
            b.id(),
            [a, b].map(|f| SurfaceKind::of(f.surface())),
        )
    }
}

/// Whether the faces of `x` and `y`, whose edges run together, the one against the other where
/// `reversed`, lie on one side of the run: each lies left of its ways ([`Rim::ways`]).
fn one_side(x: &Rim<'_>, y: &Rim<'_>, reversed: bool) -> bool {
    let along = if reversed { -1.0 } else { 1.0 };
    x.ways
        .iter()
        .any(|i| y.ways.iter().any(|j| i * j * along > 0.0))
}

/// A foot on a face's surface and the side of the face it is on, `None` where not proved.
type Foot = (Point2, Option<UvSide>);

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_num::frame::{Frame, Sense};
    use scx_testkit::bodies::made::{block, bowl, sphere};

    use super::*;
    use crate::{BooleanOp, boolean};

    const REACH: f64 = 1.001e-5;

    /// The half above or below `z = 0` of the ball of radius 5 about the origin, its poles leant
    /// by `lean` degrees.
    fn half(above: bool, lean: f64) -> Brep {
        let doc = Document::default();
        let (s, c) = scx_num::fmath::sin_cos(lean.to_radians());
        let o = Point3::new(0.0, 0.0, 0.0);
        let f = Frame::new(o, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let ball = sphere(&f, Length::from_mm(5.0), &doc).unwrap().body;
        let z = if above { 0.0 } else { -9.0 };
        let f = Frame::new(Point3::new(-9.0, -9.0, z), Vec3::Z, Vec3::X).unwrap();
        let slab = block(&f, [18.0, 18.0, 9.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&slab, &ball, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body
    }

    /// The bowl below `z = 0` whose outside is that ball's lower half, or whose seat is it,
    /// the sphere's sense reversed.
    fn bowl_of(seat: bool) -> Brep {
        let o = Point3::new(0.0, 0.0, 0.0);
        let (seam, sizes) = if seat {
            (Vec3::new(0.6, 0.8, 0.0), [5.0, 7.0])
        } else {
            (Vec3::new(-0.8, 0.6, 0.0), [3.0, 5.0])
        };
        let f = Frame::new(o, Vec3::Z, seam).unwrap();
        let [inner, outer] = sizes.map(Length::from_mm);
        bowl(&f, inner, outer, &Document::default()).unwrap().body
    }

    fn patch(b: &Brep) -> (Face<'_>, &Sphere) {
        let mut on = b.faces().filter_map(|f| match f.surface() {
            Surface::Sphere(s) if s.radius().mm() == 5.0 => Some((f, s)),
            _ => None,
        });
        let one = on.next().unwrap();
        assert!(on.next().is_none());
        one
    }

    /// Whether the domes of `a` and `b` are read on one side of every stretch of the rim they
    /// share, which has some.
    fn on_one_side(a: &Brep, b: &Brep) -> bool {
        let [(fa, sa), (fb, sb)] = [patch(a), patch(b)];
        let mut said = Vec::new();
        for x in outline(fa, sa) {
            for y in outline(fb, sb) {
                let pair = [(x.curve, x.over), (y.curve, y.over)];
                let met = together(pair, REACH, &mut Budget::unlimited(), &Stop::new());
                for run in &met.unwrap().unwrap().runs {
                    let p = x.curve.point(run.over[0].mid());
                    assert!(p.z.abs() < 1e-4, "{p:?}");
                    said.push(one_side(&x, &y, run.reversed));
                }
            }
        }
        assert!(!said.is_empty());
        assert!(said.iter().all(|s| *s == said[0]), "{said:?}");
        said[0]
    }

    fn region(a: &Brep, b: &Brep) -> Option<SharedRegion> {
        let [(fa, sa), (fb, sb)] = [patch(a), patch(b)];
        let whole = [fa, fb].map(|f| f.uv_box().unwrap());
        sphere_region(
            Operands { a, b },
            &|_, _, _| Vec::new(),
            [sa, sb],
            [fa, fb],
            [&whole[0], &whole[1]],
            REACH,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The lower half of a ball, as the outside of a bowl or as the seat of another, against
    /// either half of the ball held leant: on one side of the shared rim they share a region, on
    /// either side none, whichever way the sphere is turned.
    #[test]
    fn a_patch_turned_over_shares_the_region_it_did() {
        for (seat, sense) in [(false, Sense::Forward), (true, Sense::Reversed)] {
            let below = bowl_of(seat);
            assert_eq!(patch(&below).1.sense(), sense);
            for (above, lean) in [(true, 20.0), (true, 70.0), (false, 20.0), (false, 70.0)] {
                let other = half(above, lean);
                for (a, b) in [(&below, &other), (&other, &below)] {
                    let what = format!("lean {lean}, seat {seat}, above {above}");
                    assert_eq!(on_one_side(a, b), !above, "{what}");
                    assert_eq!(region(a, b).is_some(), !above, "{what}");
                }
            }
        }
    }

    /// The seat of one bowl and the outside of another are one patch.
    #[test]
    fn a_seat_and_the_outside_of_a_bowl_are_one_region() {
        let (seat, outside) = (bowl_of(true), bowl_of(false));
        for (a, b) in [(&seat, &outside), (&outside, &seat)] {
            assert!(on_one_side(a, b));
            assert!(region(a, b).is_some());
        }
    }
}
