// Written for solidcorex. Apache-2.0.
//! The pin's End refused where its rail passes over the end face it ends on
//! (`end.rs`'s `largest_ball_ending_on_end_face`, SolidCraft #19454).
//!
//! A run-out rail `k` on support `F` ends where it crosses the end face `E`'s surface. The
//! ball touching `F` there touches it on the curve `C` in which `E`'s surface crosses `F`'s,
//! which leaves the vertex along the blended edge's side. So the rail of a round of radius
//! `r` ends on `E` only where a ball touching `F` on `C`, and the other support `G`, has
//! radius `r`. Where `E` falls away under the round (a ridge between `G` and `E`, `E` the
//! shallower) those balls stay small: the largest of them over `C`, as far as `C` lies on
//! the face `F`, is the largest round whose rail still ends on `E`, and the End is refused
//! naming it less the fit margin.
//!
//! `C` is walked from the vertex in steps of a forty-eighth of the blended edge's length, at
//! most [`WALK_STEPS`], each point solved on both surfaces. The rail is judged only where
//! the walk comes to `C`'s end on `F`: `C` leaves `F` across its rim (the last point on `F`
//! found by bisection) or comes back onto `G`. Where that last point lies within the zone of
//! one of `F`'s edges, `C`'s end is the point where that edge's curve meets `E`'s surface,
//! the certified crossing nearest it (PF1210; the pin keeps the bisected point, up to the
//! zone off the rim, which names a fit up to a third of the zone large). Where the ball at a point is the
//! round's (its rail does end on `E`), the steps run out, or a solve fails inside `F`, the
//! walk has not seen all of `C` and nothing is judged. The largest ball walked is refined by
//! golden section over the two steps about it. Between the points walked the ball is not
//! enclosed: a larger one between them is not seen, which can only name a smaller size than
//! the largest that ends on `E`.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::{CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::Missed;
use super::past_side::{HeldPair, Pair, fit_margin, foot_on};
use crate::Run;

/// The most steps of the walk along `C`, each a forty-eighth of the blended edge's length,
/// so twice that length (the pin's `END_FACE_WALK_STEPS`).
const WALK_STEPS: usize = 96;

/// The steps of the blended edge's length (the pin's polygon of sixteen chords) and of
/// its walk (the pin's forty-eighth).
const LENGTH_CHORDS: u32 = 16;
const WALK_PARTS: f64 = 48.0;

/// The most steps of each solve: a point on both surfaces, the bisection to `F`'s rim and
/// the golden section about the largest ball (the pin's `END_FACE_SOLVE_STEPS`).
const SOLVE_STEPS: usize = 60;

/// The ball at a point of `C` (the pin's `CrossingBall`).
enum AtC {
    /// Its radius, below the round's and the margin.
    Radius(f64),
    /// As large as the round and the margin, or larger: the round's rail reaches `C`.
    Reaches,
    /// The point lies on `G`: `C` is back on the blended edge.
    OnOtherFace,
    /// Not solved.
    Unknown,
}

/// Where a point of `F`'s surface lies against the face `F`, short of off it.
#[derive(Clone, Copy)]
enum OnF {
    /// Inside it.
    Inside,
    /// On its rim, within the zone of one of its edges.
    NearEdge,
    /// On its rim where its region cannot tell, no edge within the zone.
    Near,
}

/// The walk's surfaces, faces and tolerances.
struct Walk<'a> {
    body: &'a Brep,
    f: &'a Surface,
    e: &'a Surface,
    face: FaceId,
    /// The end face `E`.
    end: FaceId,
    pair: Pair<'a>,
    tol: f64,
    zone: f64,
}

impl Walk<'_> {
    /// The point of `C` nearest `guess` and `C`'s direction there: a Newton step onto both
    /// tangent planes each time (the pin's `on_both`).
    fn on_both(
        &self,
        guess: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Vec3)>, Missed> {
        let mut p = guess;
        for _ in 0..SOLVE_STEPS {
            let (uf, a) = foot_on(self.f, p, budget, stop)?;
            let (ue, b) = foot_on(self.e, p, budget, stop)?;
            let (Some(nf), Some(ne)) = (
                self.f.normal(uf, [Approach::Above; 2]),
                self.e.normal(ue, [Approach::Above; 2]),
            ) else {
                return Ok(None);
            };
            let (nf, ne) = (Vec3::from(nf), Vec3::from(ne));
            if (a - p).length() <= self.tol && (b - p).length() <= self.tol {
                return Ok(Some((a, nf.cross(ne))));
            }
            let c = nf.dot(ne);
            let det = 1.0 - c * c;
            if det <= EFF_ZERO {
                return Ok(None);
            }
            let (to_f, to_e) = ((a - p).dot(nf), (b - p).dot(ne));
            p = p + nf * ((to_f - c * to_e) / det) + ne * ((to_e - c * to_f) / det);
        }
        Ok(None)
    }

    /// Whether `p` lies within the zone of an edge of shape `shape`, its foot over the edge's
    /// own span only (an arc's circle runs on past it).
    fn near_edge(
        &self,
        shape: &EdgeShape,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Missed> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return Ok(false);
        };
        match curve.invert_within(p, Some(interval), budget, stop) {
            Ok(Inversion::Inside(foot)) => {
                Ok(foot.distance <= self.zone && interval.contains_value(foot.at, 0.0))
            }
            Ok(_) => Ok(false),
            Err(CurveError::Exhausted(x)) => Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => Err(Missed::Stopped),
            Err(_) => Err(Missed::Unread),
        }
    }

    /// Where a point of `F`'s surface lies against the face `F`: `None` off it.
    fn on_face(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Option<OnF>, Missed> {
        let Some(face) = self.body.face(self.face) else {
            return Ok(None);
        };
        for u in face.uses() {
            if self.near_edge(u.edge().shape(), p, budget, stop)? {
                return Ok(Some(OnF::NearEdge));
            }
        }
        let (uv, _) = foot_on(self.f, p, budget, stop)?;
        Ok(match crate::trace::side_on(face, uv, None) {
            Ok(UvSide::Inside) => Some(OnF::Inside),
            Ok(UvSide::Near) => Some(OnF::Near),
            Ok(UvSide::Outside) => None,
            Err(_) => return Err(Missed::Unread),
        })
    }

    /// `C`'s end on `F`'s rim from `q`, the last point of `C` on `F` found by bisection,
    /// within the zone of one of `F`'s edges (PF1210): the certified crossing of `E`'s surface
    /// with the curves of the edges of `F` within the zone of `q` (more than one at a
    /// vertex), nearest `q`. Such a crossing lies on `F`, which the edge bounds, and on `E`,
    /// so on `C`; it lies within the walk's step `step` of `q`, as `C` crosses the rim within
    /// the step that left `F`. A crossing not certified, or none there, is
    /// [`Missed::Unread`]: never `q` itself.
    fn on_rim(
        &self,
        q: Point3,
        step: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, Missed> {
        let (Some(face), Some(end)) = (self.body.face(self.face), self.body.face(self.end)) else {
            return Err(Missed::Unread);
        };
        let res = self.body.resolution();
        let mut nearest: Option<(f64, Point3)> = None;
        for u in face.uses() {
            let edge = u.edge();
            if !self.near_edge(edge.shape(), q, budget, stop)? {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // `E`'s uv over the edge and `q`, as geom's `meets` lays it: a NURBS surface's
            // domain, else the face's box with the feet of the edge's ends, middle and `q`,
            // padded
            let on = if let Surface::Nurbs(n) = self.e {
                n.domain()
            } else {
                let mut feet = Vec::with_capacity(4);
                for p in [
                    curve.point(interval.min()),
                    curve.point(interval.mid()),
                    curve.point(interval.max()),
                    q,
                ] {
                    feet.push(foot_on(self.e, p, budget, stop)?.0);
                }
                Extent2d::hull(feet)
                    .map(|b| end.uv_box().map_or(b, |a| a.union(b)))
                    .and_then(|b| crate::geom::padded(&b))
                    .ok_or(Missed::Unread)?
            };
            let hits =
                match scx_surface::intersect_curve(curve, interval, self.e, &on, res, budget, stop)
                {
                    Ok(hits) => hits,
                    Err(scx_surface::SurfaceError::Exhausted(x)) => {
                        return Err(Missed::Exhausted(x));
                    }
                    Err(scx_surface::SurfaceError::Stopped) => return Err(Missed::Stopped),
                    Err(_) => return Err(Missed::Unread),
                };
            for h in hits {
                // an edge on `E` over a stretch (`Overlap`) is `C` along the rim: no one end
                if let scx_surface::CurveSurfaceHit::Point { point, .. } = h {
                    let d = (point - q).length();
                    if d <= step && nearest.is_none_or(|(n, _)| d < n) {
                        nearest = Some((d, point));
                    }
                }
            }
        }
        nearest.map(|(_, p)| p).ok_or(Missed::Unread)
    }

    /// The ball touching `F` at `p` and `G`, judged up to the round's and the margin.
    fn ball(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<AtC, Missed> {
        Ok(match self.pair.ball(p, budget, stop)? {
            Some(b) if b.on_g => AtC::OnOtherFace,
            Some(b) if !b.within => AtC::Reaches,
            Some(b) => AtC::Radius(b.rho),
            None => AtC::Unknown,
        })
    }
}

/// Whether rail `k` of `run` leaves its support's face on the end face's surface `e` at the
/// run's end (`last` or first), within the body's approximation. The surface is read untrimmed,
/// so this does not show that the round ends on that face; it only withholds the size limit the
/// balls of the walk come to, which then says nothing of the round (row `PF7381`: beside a wall that holds both sides of a thin part, the ball nearest the
/// walk's point touches the other side, and named 1.13 for a round that ends at 2.42).
fn ends_on(
    body: &Brep,
    run: &Run,
    k: usize,
    e: &Surface,
    last: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let end = usize::from(last);
    let (Some(ends), Some(rail), Some(s)) = (
        run.ends().get(k).copied(),
        run.rails().get(k).copied(),
        run.blend().supports().get(k),
    ) else {
        return Ok(false);
    };
    let (Some(crate::TraceEnd::Boundary { .. }), Some(&t)) = (ends.get(end), rail.get(end)) else {
        return Ok(false);
    };
    let p = s.surface().point(s.rail().point(t));
    let (_, q) = foot_on(e, p, budget, stop)?;
    Ok((p - q).length() <= body.resolution().approx().mm())
}

/// The pin's `largest_ball_ending_on_end_face` for rail `k` of `run`, which ran out at vertex
/// `v` (spine parameter `tv`) of blended edge `e` without crossing end face `f`'s surface:
/// the largest round whose rail still ends on `f`, less the fit margin (`margin_tol` the
/// blended edge's tolerance), where `f` falls away under the round (module docs). `None`
/// where nothing is judged: `f` a support, a section other than a round's or a
/// chamfer's, a ball's radii that differ, the walk not seeing all of `C`, or the round's rail reaching `C`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)] // one judgement: the lookups, the walk, the two refinements
pub(crate) fn fit(
    body: &Brep,
    run: &Run,
    e: EdgeId,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    if f == support || f == g {
        return Ok(None);
    }
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let (Some(edge), Some(vertex), Some(end)) = (body.edge(e), body.vertex(v), body.face(f)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    if ends_on(
        body,
        run,
        k,
        end.surface(),
        tv > interval.mid(),
        budget,
        stop,
    )? {
        return Ok(None);
    }
    // the pin's constant offsets, one on both sides (below): a round, or an equal chamfer,
    // the chord of the same ball (row PF1990: the pin judges its chamfer solver's offsets as
    // a round's, and the ball's rail is the same whatever the section)
    if !matches!(run.blend().section(), Section::Circle | Section::Chord) {
        return Ok(None);
    }
    let Ok(st) = run
        .blend()
        .station_from(tv, supports.each_ref().map(|s| s.rail().point(tv)))
    else {
        return Ok(None);
    };
    // a chamfer held from the edge is judged by its distance on `F`, whatever its offsets there
    // (row `PF1992`; the module docs of `past_side`)
    let held = HeldPair::of(run, k);
    let radius = if let Some(h) = held {
        h.asked
    } else {
        let [o0, o1] = st.offsets();
        let radius = st.radius();
        if radius <= 0.0 || (o0.abs() - o1.abs()).abs() > EFF_ZERO * (1.0 + radius) {
            return Ok(None);
        }
        radius
    };
    // the blended edge's length, a polygon of sixteen chords, and its way from the vertex
    let start = vertex.point();
    let (lo, hi) = (interval.min(), interval.max());
    let at = |i: u32| curve.point(lo + (hi - lo) * f64::from(i) / f64::from(LENGTH_CHORDS));
    let (first, last) = (at(0), at(LENGTH_CHORDS));
    let length: f64 = (1..=LENGTH_CHORDS)
        .map(|i| (at(i) - at(i - 1)).length())
        .sum();
    if length.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok(None);
    }
    let from_start = (first - start).length() <= (last - start).length();
    let inward = curve.point(if from_start {
        lo + 1e-3 * (hi - lo)
    } else {
        hi - 1e-3 * (hi - lo)
    }) - start;
    let step = length / WALK_PARTS;
    let zone = body.resolution().zone().mm();
    let margin = fit_margin(held.is_some(), margin_tol, zone);
    let most_judged = radius + margin;
    let walk = Walk {
        body,
        f: sf.surface(),
        e: end.surface(),
        face: support,
        end: f,
        pair: Pair {
            f: sf.surface(),
            side: sf.side(),
            g: sg.surface(),
            held,
            radius: most_judged,
            on_g_tol: body
                .face(g)
                .and_then(scx_brep::Face::accuracy)
                .map_or(zone, |a| a.length().mm().max(zone)),
        },
        // the pin's 1e-3 of the body's tolerance
        tol: 1e-3 * zone,
        zone,
    };
    let Some((mut p, along)) = walk.on_both(start, budget, stop)? else {
        return Ok(None);
    };
    let Some(mut d) = along.normalized().map(|u| *u) else {
        return Ok(None);
    };
    if d.dot(inward) < 0.0 {
        d = -d;
    }
    let mut walked = vec![(p, 0.0_f64)];
    let (mut reached, mut ended) = (false, false);
    // the step that left F, or that no point of C was solved at
    let mut left: Option<Point3> = None;
    for _ in 0..WALK_STEPS {
        let ahead = p + d * step;
        let Some((q, along)) = walk.on_both(ahead, budget, stop)? else {
            left = Some(ahead);
            break;
        };
        if walk.on_face(q, budget, stop)?.is_none() {
            left = Some(q);
            break;
        }
        match walk.ball(q, budget, stop)? {
            AtC::Reaches => {
                reached = true;
                break;
            }
            AtC::OnOtherFace => {
                ended = true;
                break;
            }
            AtC::Unknown => break,
            AtC::Radius(rho) => walked.push((q, rho)),
        }
        let Some(mut u) = along.normalized().map(|u| *u) else {
            break;
        };
        if u.dot(d) < 0.0 {
            u = -u;
        }
        p = q;
        d = u;
    }
    if reached {
        return Ok(None);
    }
    // the last point of C on F before the step past it: C ends there only on F's rim
    if let Some(off) = left {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let mut last = None;
        for _ in 0..SOLVE_STEPS {
            let mid = 0.5 * (lo + hi);
            let on = match walk.on_both(p + (off - p) * mid, budget, stop)? {
                Some((q, _)) => walk.on_face(q, budget, stop)?.map(|on| (q, on)),
                None => None,
            };
            if on.is_some() {
                lo = mid;
                last = on;
            } else {
                hi = mid;
            }
        }
        // C's end within the zone of a rim edge: the edge's exact crossing with E (PF1210)
        let last = match last {
            Some((q, OnF::NearEdge)) => Some((
                walk.on_rim(q, (off - p).length(), budget, stop)?,
                OnF::NearEdge,
            )),
            other => other,
        };
        match last {
            Some((q, on)) => match walk.ball(q, budget, stop)? {
                AtC::Reaches => return Ok(None),
                AtC::Radius(rho) => {
                    walked.push((q, rho));
                    ended = !matches!(on, OnF::Inside);
                }
                AtC::OnOtherFace => ended = true,
                AtC::Unknown => {}
            },
            None => {
                ended = matches!(
                    walk.on_face(p, budget, stop)?,
                    Some(OnF::NearEdge | OnF::Near)
                );
            }
        }
    }
    // a walk that ran out of steps, or stopped inside F, has not seen all of C
    if !ended || walked.len() < 2 {
        return Ok(None);
    }
    let (mut at_i, mut most) = (0, 0.0_f64);
    for (i, &(_, rho)) in walked.iter().enumerate() {
        if rho > most {
            (at_i, most) = (i, rho);
        }
    }
    // an inner largest ball: golden section over the two chords about it
    if let (Some(&(before, _)), Some(&(here, _)), Some(&(after, _))) = (
        at_i.checked_sub(1).and_then(|i| walked.get(i)),
        walked.get(at_i),
        walked.get(at_i + 1),
    ) {
        let mut reaches = false;
        let mut rho_at = |x: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            let guess = if x < 0.0 {
                here + (before - here) * -x
            } else {
                here + (after - here) * x
            };
            let Some((q, _)) = walk.on_both(guess, budget, stop)? else {
                return Ok(None);
            };
            if walk.on_face(q, budget, stop)?.is_none() {
                return Ok(None);
            }
            Ok(match walk.ball(q, budget, stop)? {
                AtC::Reaches => {
                    reaches = true;
                    Some(most_judged)
                }
                AtC::Radius(rho) => Some(rho),
                AtC::OnOtherFace | AtC::Unknown => None,
            })
        };
        let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = (-1.0_f64, 1.0_f64);
        let mut c = b - gold * (b - a);
        let mut x = a + gold * (b - a);
        let (mut at_c, mut at_x) = (rho_at(c, budget)?, rho_at(x, budget)?);
        for _ in 0..SOLVE_STEPS {
            let (Some(rc), Some(rx)) = (at_c, at_x) else {
                break;
            };
            most = most.max(rc).max(rx);
            if rc >= rx {
                (b, x, at_x) = (x, c, at_c);
                c = b - gold * (b - a);
                at_c = rho_at(c, budget)?;
            } else {
                (a, c, at_c) = (c, x, at_x);
                x = a + gold * (b - a);
                at_x = rho_at(x, budget)?;
            }
        }
        if reaches {
            return Ok(None);
        }
    }
    if most >= most_judged {
        return Ok(None);
    }
    let fit = most - margin;
    Ok((fit > 0.0).then(|| held.map_or(fit, |h| h.named(fit))))
}
