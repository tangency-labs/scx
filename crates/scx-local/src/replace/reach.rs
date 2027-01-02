// Written for solidcorex. Apache-2.0.
//! How far a kept NURBS face round a replacement is continued (row `PT80c`, the pin's
//! `offset_executive::reach::local_extension_reach` and `p1.rs::record_extension_reach`'s
//! local branch).
//!
//! A kept face `f` beside replaced faces meets their new surfaces somewhere past its old
//! edges. The pin's executive extends `f`'s surface by the margin `reach + shift`, at least
//! the body's tolerance; here a face whose margin is within the tolerance is not continued
//! at all ([`LocalReach::margin`], row `PT80d`):
//!
//! - **shift**: the farthest a point of `f`'s boundary stands from a new surface beside it
//!   (each edge station from its moved neighbour's, each vertex from every moved face's
//!   there);
//! - **reach**: the farthest from its boundary point that `f`'s surface meets the new
//!   surfaces: at each station of an edge with a moved neighbour `g`, the point on `f`, on
//!   `S'(g)` and in the edge's normal section there; at each vertex where a face moves, the
//!   point on `f` and on every two others' surfaces there (`S'` where moved).
//!
//! Each meeting is found by Newton's method on the surfaces' tangent planes from their feet
//! (and the section plane), from the boundary point. Faces tangent there or apart (the
//! planes' normals within [`MARGIN_ANGLE`] of dependent, the pin's executive default), and a
//! meeting not found within [`STEPS`], add no reach, as the pin's tangent and apart pairs add
//! none. A replaced face whose new surface is a net of four points in a plane ([`super::chart`]) is sized the same
//! way on that surface (row `PF8857`). A face with no neighbour (every edge a seam or lamina edge) has no margin.
//!
//! **A carried net** (row PF9549). A net moved whole by a rigid map is the old one, and the pin
//! extends it as any other face. It is sized as a kept face is, with the map undone on the
//! others ([`Work::moved_beside`]): what counts is how the faces moved past each other.
//!
//! **A smooth joint** (row PF12122). A wall that ran smoothly into `g` has no meeting to be found
//! from their edge: the tangent planes are one. Where `g`'s new surface stands off by `d` and bends
//! by a radius `r` along the way out, the wall goes on straight to it over `sqrt(d (2 r + d))`: the
//! half chord of the grown circle. With the ball end of a pin grown by 1 from 7, that is 3.87. Only a
//! wall that stays is run on so, and only where a straight edge of it ends on the joint
//! ([`Work::runs_into`]): that edge takes the far meeting ([`super::same_sense`]), any other the near one.
//!
//! The other way round, a flat chart that ran smoothly into a round that stays and moves in by `d` meets it
//! again `sqrt(d (2 r - d))` past their edge, the half chord of the round at that depth. It is sized
//! by the same length as above, which is no less ([`Work::reach_into_round`], issue 3968).
//!
//! **Certified shift.** Where the new surface beside an edge is a plane, cylinder, cone or
//! sphere, its move is bounded over the whole edge in interval arithmetic (`bound`, the
//! pin's `edge_interval_maximum` with `plane_distance` and `quadric_distance_piece`), and at
//! a vertex by `point_distance`; any other new surface's move is read at the stations below.
//!
//! **Certified reach.** Beside such a new surface the meeting with the kept net is bounded
//! over the whole edge in its normal sections (`bound::edge_reach`, the pin's net pieces),
//! and at a vertex the kept net's meeting with two planes, a plane and such a quadric, two
//! such quadrics, or a plane and another NURBS surface is proved there ([`Work::corner`],
//! the pin's `corner` arms for a kept net).
//!
//! **Sampled sizing, not Sampled results.** The pin bounds each meeting in interval
//! arithmetic because its executive trusts the extension, and refuses where it cannot; a
//! meeting not proved above, beside any other new surface, or at any other corner is read
//! here at [`MARGIN_STATIONS`] stations per edge and at the vertices. The
//! kept face is always a NURBS surface (`Work::widen` continues no other kind), the pin's
//! `Exact::Net`, so the pin's arms for a kept plane or quadric (`plane_pair`,
//! `plane_quadric_piece`, `quadric_pair_piece`, `parallel_quadrics`, ...) have no case here. It sizes the continuation and nothing else: every section the replacement
//! cuts on the continued surface is certified over the domain it has, and an edge or
//! vertex that runs past it is the gap refusal. A short margin costs a refusal, never a
//! wrong body (as `PT80`'s offset margin, 04 12-02). The margin's basis is
//! [`MARGIN_BASIS`](scx_surface::MARGIN_BASIS), owed `ReachSampled`: no entity records it.
//! Beyond `f`'s domain its surface is read through its inversion (the foot at the boundary
//! and its tangent plane): first order past the patch, the continuation's second ask
//! ([`scx_surface::extend_ruled_by_margin`]) covering rows that narrow.

use scx_brep::{EdgeShape, FaceId};
use scx_num::domain::ParamDomain;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::axial::quadric_pair;
use scx_surface::{MARGIN_ANGLE, MARGIN_STATIONS, Surface};

use super::chart::Chart;
use super::{SIDES, Work, absent};

mod bound;
mod net;
use crate::error::LocalError;

/// Newton steps a meeting is given before it is taken as not found.
const STEPS: usize = 16;

/// The local foot's Gauss-Newton steps before it falls back to a certified inversion.
const FOOT_STEPS: usize = 8;

/// One surface a meeting lies on: the surface and the uv of its last foot, carried from
/// station to station so only the first foot is a certified inversion.
#[derive(Clone, Copy)]
struct On<'s> {
    surface: &'s Surface,
    near: Option<Point2>,
}

/// What the margin found: the farthest meeting and the farthest move.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct LocalReach {
    pub(crate) reach: f64,
    pub(crate) shift: f64,
}

impl LocalReach {
    /// The continuation's margin, `reach + shift` (the pin's `record_extension_reach`);
    /// `None` where that is within `tol`: nothing moved beside the face (a face put on the
    /// plane through its own edges, as the blends' flattening does).
    ///
    /// The pin floors the margin at `tol` there; its own comment notes that this floor is
    /// then the only margin, and a tolerance-sized extension changes nothing it builds.
    /// Here a continuation that short is worse than none: it adds an end piece a few
    /// millionths of the domain wide, too thin for the sections' subdivision to prove apart
    /// from or crossing a new surface (`Unresolved` at the corner, row `PT80d`), where the
    /// face's own domain is cut cleanly. So such a face is not continued.
    pub(crate) fn margin(self, tol: f64) -> Option<f64> {
        let m = self.reach + self.shift;
        (m > tol).then_some(m)
    }
}

/// The solution of the three planes `n_i . x = r_i`, `None` where their normals are within
/// [`MARGIN_ANGLE`] of dependent.
pub(super) fn three_planes(n: [Vec3; 3], r: [f64; 3]) -> Option<Vec3> {
    let (bc, ca, ab) = (n[1].cross(n[2]), n[2].cross(n[0]), n[0].cross(n[1]));
    let det = n[0].dot(bc);
    // each normal is a unit vector: the triple product is at most the sine of the angle
    // between any two of them (two faces and the section square to their edge: exactly it)
    // NaN fails too
    if det.abs().partial_cmp(&scx_num::fmath::sin(MARGIN_ANGLE))
        != Some(core::cmp::Ordering::Greater)
    {
        return None;
    }
    Some((bc * r[0] + ca * r[1] + ab * r[2]) * (1.0 / det))
}

/// `x` held inside `d` where `d` has ends.
fn held(d: ParamDomain, x: f64) -> f64 {
    match d {
        ParamDomain::Bounded(e) => e.clamp_value(x),
        ParamDomain::AtLeast { from, .. } => x.max(from),
        ParamDomain::AtMost { to, .. } => x.min(to),
        _ => x,
    }
}

/// The foot of `x` on `s` by Gauss-Newton from `uv` on the first jet, the parameter
/// [`held`] in the domain; `None` where the steps do not settle within a tenth of `tol`
/// in [`FOOT_STEPS`] or the tangents are degenerate.
fn local_foot(s: &Surface, mut uv: Point2, x: Point3, tol: f64) -> Option<Point2> {
    let d = s.domain();
    for _ in 0..FOOT_STEPS {
        let j = s.jet::<1>(uv, SIDES);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let r = x.to_vec() - j.point();
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        if det.partial_cmp(&(f64::EPSILON * a * c)) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let (gu, gv) = (su.dot(r), sv.dot(r));
        let du = (c * gu - b * gv) / det;
        let dv = (a * gv - b * gu) / det;
        let next = Point2::new(held(d.u, uv.x + du), held(d.v, uv.y + dv));
        let moved = su * (next.x - uv.x) + sv * (next.y - uv.y);
        uv = next;
        if !moved.length().is_finite() {
            return None;
        }
        if moved.length() <= 0.1 * tol {
            return Some(uv);
        }
    }
    None
}

impl Work<'_, '_> {
    /// The foot of `x` on `on` and its unit normal there: Gauss-Newton on the surface's
    /// first jet from the last foot, the parameter held inside a bounded domain (so past
    /// the patch the foot stays on its edge and the tangent plane there continues it to
    /// first order); the caller's place starts it, else one certified inversion, and one again
    /// where the local steps do not settle in [`FOOT_STEPS`].
    fn foot_normal(
        &mut self,
        on: &mut On<'_>,
        x: Point3,
    ) -> Result<Option<(Point3, Vec3)>, LocalError> {
        let uv = if let Some(uv) = on
            .near
            .and_then(|uv| local_foot(on.surface, uv, x, self.tol))
        {
            uv
        } else {
            let inv = on
                .surface
                .invert(x, on.near, None, self.budget, self.stop)?;
            inv.foot().at
        };
        on.near = Some(uv);
        let Some(n) = on.surface.normal(uv, SIDES) else {
            return Ok(None);
        };
        Ok(Some((on.surface.point(uv), n.as_vec())))
    }

    /// Where `a` and `b` meet with the plane through `p` square to `across` (`Some`), or
    /// all three surfaces of `on` meet (`across` `None`), by Newton's method from `p`
    /// (module docs); `None` where tangent, apart or not found.
    fn meeting(
        &mut self,
        on: &mut [On<'_>],
        p: Point3,
        across: Option<Vec3>,
    ) -> Result<Option<Point3>, LocalError> {
        let mut x = p;
        for _ in 0..STEPS {
            let mut n = [Vec3::ZERO; 3];
            let mut r = [0.0; 3];
            let count = if across.is_some() { 2 } else { 3 };
            for ((s, ni), ri) in on.iter_mut().zip(&mut n).zip(&mut r).take(count) {
                let Some((q, m)) = self.foot_normal(s, x)? else {
                    return Ok(None);
                };
                *ni = m;
                *ri = m.dot(q.to_vec());
            }
            if let Some(t) = across {
                n[2] = t;
                r[2] = t.dot(p.to_vec());
            }
            let Some(next) = three_planes(n, r) else {
                return Ok(None);
            };
            let next = Point3::new(next.x, next.y, next.z);
            let step = next.distance(x);
            x = next;
            if !step.is_finite() {
                return Ok(None);
            }
            if step <= self.tol {
                return Ok(Some(x));
            }
        }
        Ok(None)
    }

    /// How far past the edge on `curve`, over `run`, where `own` ran smoothly into `was`, it is to go
    /// on to meet `new`, in `was`'s place (module docs, **A smooth joint**): 0 where the two did
    /// not touch there, or where `new` stays or is flat.
    fn reach_past_joint(
        &mut self,
        [own, was, new]: [&Surface; 3],
        curve: &scx_curve::Curve,
        (lo, hi): (f64, f64),
    ) -> Result<f64, LocalError> {
        let mut on = [own, was, new].map(|surface| On {
            surface,
            near: None,
        });
        let mut far = 0.0_f64;
        for i in 0..=MARGIN_STATIONS {
            let t = lo + (hi - lo) * f64::from(i) / f64::from(MARGIN_STATIONS);
            let p = curve.point(t);
            let along = curve.jet::<1>(t, Approach::Above).d[0];
            let (Some((_, a)), Some((_, b))) = (
                self.foot_normal(&mut on[0], p)?,
                self.foot_normal(&mut on[1], p)?,
            ) else {
                return Ok(0.0);
            };
            if a.cross(b).length() > super::SQUARE {
                return Ok(0.0);
            }
            let Some((q, _)) = self.foot_normal(&mut on[2], p)? else {
                continue;
            };
            let bend = on[2]
                .near
                .and_then(|uv| new.normal_curvature(uv, SIDES, a.cross(along)));
            if let Some(bend) = bend.filter(|b| b.along != 0.0) {
                let off = q.distance(p);
                far = far.max((off * (2.0 / bend.along.abs() + off)).sqrt());
            }
        }
        Ok(if far.is_finite() { far } else { 0.0 })
    }

    /// How far past the edge on `curve`, over `run`, a wall that lay on `was` there and moves to `now` goes on to
    /// meet the `round` it ran smoothly into, which stays (module docs, **A smooth joint**): 0 where the two
    /// did not touch there or the round is flat.
    ///
    /// perf: three feet at each of [`MARGIN_STATIONS`] and one stations of an edge of a moved flat net with a
    /// face that stays.
    fn reach_into_round(
        &mut self,
        [was, round, now]: [&Surface; 3],
        curve: &scx_curve::Curve,
        (lo, hi): (f64, f64),
    ) -> Result<f64, LocalError> {
        let mut on = [was, round, now].map(|surface| On {
            surface,
            near: None,
        });
        let mut far = 0.0_f64;
        for i in 0..=MARGIN_STATIONS {
            let t = lo + (hi - lo) * f64::from(i) / f64::from(MARGIN_STATIONS);
            let p = curve.point(t);
            let along = curve.jet::<1>(t, Approach::Above).d[0];
            let (Some((_, a)), Some((_, b))) = (
                self.foot_normal(&mut on[0], p)?,
                self.foot_normal(&mut on[1], p)?,
            ) else {
                return Ok(0.0);
            };
            if a.cross(b).length() > super::SQUARE {
                return Ok(0.0);
            }
            let Some((q, n)) = self.foot_normal(&mut on[2], p)? else {
                continue;
            };
            let bend = on[1]
                .near
                .and_then(|uv| round.normal_curvature(uv, SIDES, a.cross(along)));
            if let Some(bend) = bend.filter(|b| b.along != 0.0) {
                let off = (p - q).dot(n).abs();
                far = far.max((off * (2.0 / bend.along.abs() + off)).sqrt());
            }
        }
        Ok(if far.is_finite() { far } else { 0.0 })
    }

    /// How the kept net `n` and the surfaces of `two` meet at the vertex `p` (the pin's
    /// `corner` arms for a kept net): two planes ([`net::corner_with_net`]), a plane and a
    /// cylinder, cone or sphere ([`net::plane_quadric_and_net_meet`]), two of those
    /// ([`net::quadrics_and_net_meet`], or no one point where they are parallel surfaces,
    /// [`quadric_pair`] either way round), or a plane and another NURBS surface
    /// ([`net::plane_and_nets_meet`]), each from `foot`, the vertex's parameters on `n`.
    /// `None` for any other three or where not proved: the meeting is then read by Newton's
    /// method (module docs).
    fn corner(
        &mut self,
        n: &net::Net<'_>,
        foot: [f64; 2],
        p: Point3,
        two: [On<'_>; 2],
    ) -> Result<Option<net::Corner>, LocalError> {
        use bound::Class::{Plane, Quadric};
        use net::Corner::{Nowhere, Within};
        let x = p.to_vec();
        let [c, d] = two.map(|o| bound::Class::of(o.surface));
        let first_other = c.is_none();
        Ok(match (c, d) {
            (Some(Plane(a)), Some(Plane(b))) => {
                let sine = scx_num::fmath::sin(MARGIN_ANGLE);
                net::corner_with_net(x, a, b, n, sine, self.tol, foot)
            }
            (Some(Plane(a)), Some(Quadric(q, _))) | (Some(Quadric(q, _)), Some(Plane(a))) => {
                net::plane_quadric_and_net_meet(n, &q, a, x, foot).map(Within)
            }
            (Some(Quadric(a, _)), Some(Quadric(b, _))) => {
                if quadric_pair(&a, &b, self.tol).is_some()
                    && quadric_pair(&b, &a, self.tol).is_some()
                {
                    Some(Nowhere)
                } else {
                    net::quadrics_and_net_meet(n, &a, &b, x, foot).map(Within)
                }
            }
            (Some(Plane(a)), None) | (None, Some(Plane(a))) => {
                let mut other = if first_other { two[0] } else { two[1] };
                let Some(m) = net::Net::of(other.surface) else {
                    return Ok(None);
                };
                self.foot_normal(&mut other, p)?;
                other.near.and_then(|uv| {
                    net::plane_and_nets_meet(n, &m, a, x, [foot, [uv.x, uv.y]]).map(Within)
                })
            }
            _ => None,
        })
    }

    /// Whether `f` is a net the rigid map carries that is continued as the old one (row PF9549). A
    /// flat chart is continued where it now lies ([`super::chart`]).
    pub(super) fn rides(&self, f: FaceId) -> bool {
        self.carries_face(f)
            && matches!(self.new.get(&f), Some(Surface::Nurbs(n)) if Chart::of(n).is_none())
    }

    /// The surface face `g` takes as seen from face `f`, `None` where it stays as it stood to
    /// it. A net the rigid map carries sees the others moved by the map undone, and those
    /// carried with it still (row PF9549, [`Work::rides`]). Another replaced face meets each
    /// neighbour, moved or not, a kept one on its own continuation where it has one (row `PF8857`).
    fn moved_beside(&self, f: FaceId, g: FaceId) -> Result<Option<Surface>, LocalError> {
        let Some(carry) = self.carry.as_ref().filter(|_| self.rides(f)) else {
            return Ok(match self.new.get(&g) {
                None if self.new.contains_key(&f) => {
                    Some(self.surface(g).ok_or_else(|| absent(g.into()))?.clone())
                }
                s => s.cloned(),
            });
        };
        if self.carries_face(g) {
            return Ok(None);
        }
        let Some(back) = carry.map.inverse() else {
            return Ok(None);
        };
        let own = self.own(g).ok_or_else(|| absent(g.into()))?;
        Ok(Some(own.transformed(&back)?.0))
    }

    /// Whether the faces beside `f`, a net the rigid map carries, now cut it past the net's own
    /// ends (row PF9549), read at the stations its reach is read at. A net they still cut within
    /// its ends is met as it is.
    ///
    /// Nor is a wall continued that ran smoothly into a face that stays (a round no one reads as
    /// a round): the two part when it moves, and where they cross instead depends on how each is
    /// continued. The wall gone on past its end met the round's continuation up its side.
    ///
    /// perf: up to [`MARGIN_STATIONS`] and one meetings for each edge of a carried net with a
    /// face that stays, and a foot for each.
    pub(super) fn runs_off_its_net(&mut self, f: FaceId) -> Result<bool, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let own = face.surface().clone();
        if !matches!(own, Surface::Nurbs(_)) {
            return Ok(false);
        }
        let mut off = false;
        for u in face.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let Some(g) = edge.fins().map(|x| x.face).find(|g| *g != f) else {
                continue;
            };
            let Some(new) = self.moved_beside(f, g)? else {
                continue;
            };
            let other = self.body.face(g).ok_or_else(|| absent(g.into()))?;
            let other = other.surface().clone();
            let on = |surface| On {
                surface,
                near: None,
            };
            let p = curve.point(interval.mid());
            if let (Some((_, a)), Some((_, b))) = (
                self.foot_normal(&mut on(&own), p)?,
                self.foot_normal(&mut on(&other), p)?,
            ) && a.cross(b).length() <= super::SQUARE
            {
                return Ok(false);
            }
            let mut two = [on(&own), on(&new)];
            for i in 0..=MARGIN_STATIONS {
                if off {
                    break;
                }
                let t =
                    interval.min() + interval.length() * f64::from(i) / f64::from(MARGIN_STATIONS);
                let Some(across) = curve.jet::<1>(t, Approach::Above).d[0].normalized() else {
                    continue;
                };
                let met = self.meeting(&mut two, curve.point(t), Some(across.as_vec()))?;
                // not found: it may well be past the end
                off = match met {
                    Some(x) => self.foot(&own, x)?.1 > self.tol,
                    None => true,
                };
            }
        }
        Ok(off)
    }

    /// The reach and shift of the face `f` among the faces that move beside it (module docs), each
    /// as `f` sees it ([`Work::moved_beside`]): on its new surface where it is replaced itself (row
    /// `PF8857`), on its old one where the rigid map carries it (row PF9549); `None` for a face with
    /// no neighbour.
    pub(super) fn local_reach(&mut self, f: FaceId) -> Result<Option<LocalReach>, LocalError> {
        let body = self.body;
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let own = if self.rides(f) {
            face.surface().clone()
        } else {
            self.own(f).ok_or_else(|| absent(f.into()))?.clone()
        };
        // its uv says nothing on a new surface
        let kept = self.rides(f) || !self.new.contains_key(&f);
        let mut found = LocalReach::default();
        let mut met = false;
        let mut vertices = Vec::new();
        for lp in face.loops() {
            for u in lp.uses() {
                let edge = u.edge();
                vertices.extend(edge.ends());
                let Some(g) = edge.fins().map(|x| x.face).find(|&g| g != f) else {
                    continue;
                };
                met = true;
                // A round slides along this face: their edge is carried, with no meet to read.
                if let Some(c) = self.carry.as_ref()
                    && c.still.contains(&f)
                    && c.faces.contains(&g)
                {
                    for v in edge.ends() {
                        let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                        let far = c.map.apply(p).distance(p);
                        found.shift = found.shift.max(far);
                        found.reach = found.reach.max(far);
                    }
                    continue;
                }
                let Some(new) = self.moved_beside(f, g)? else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let (lo, hi) = (interval.min(), interval.max());
                // a new plane or axial quadric's move along the edge, certified
                let shift = bound::Class::of(&new)
                    .and_then(|c| bound::edge_maximum(&c, curve, lo, hi, self.tol));
                if let Some(s) = shift {
                    found.shift = found.shift.max(s);
                }
                let mut on = [
                    On {
                        surface: &own,
                        near: kept.then(|| u.uv_at(lo)),
                    },
                    On {
                        surface: &new,
                        near: None,
                    },
                ];
                // a new plane or axial quadric's meeting with the kept net, certified over
                // the edge's normal sections, from the edge's start on the net
                let certified = match (bound::Class::of(&new), net::Net::of(&own)) {
                    (Some(c), Some(n)) => {
                        if on[0].near.is_none() {
                            self.foot_normal(&mut on[0], curve.point(lo))?;
                        }
                        on[0].near.and_then(|uv| {
                            let mut guess = net::Guess::from([uv.x, uv.y]);
                            bound::edge_reach(&c, &n, curve, lo, hi, self.tol, &mut guess)
                        })
                    }
                    _ => None,
                };
                if self.runs_into(f, edge.ends(), g)? {
                    let was = body.face(g).ok_or_else(|| absent(g.into()))?.surface();
                    let r = self.reach_past_joint([&own, was, &new], curve, (lo, hi))?;
                    found.reach = found.reach.max(r);
                }
                // `f` moved, a flat chart (nothing else given anew is continued), beside a round that stays
                if self.new.contains_key(&f) && !self.rides(f) && !self.new.contains_key(&g) {
                    let r = self.reach_into_round([face.surface(), &new, &own], curve, (lo, hi))?;
                    found.reach = found.reach.max(r);
                }
                if let Some(r) = certified {
                    found.reach = found.reach.max(r);
                    if shift.is_some() {
                        continue;
                    }
                }
                for i in 0..=MARGIN_STATIONS {
                    let t = lo + (hi - lo) * f64::from(i) / f64::from(MARGIN_STATIONS);
                    let p = curve.point(t);
                    let Some(across) = curve.jet::<1>(t, Approach::Above).d[0].normalized() else {
                        continue;
                    };
                    if shift.is_none()
                        && let Some((q, _)) = self.foot_normal(&mut on[1], p)?
                    {
                        found.shift = found.shift.max(q.distance(p));
                    }
                    if certified.is_none()
                        && let Some(x) = self.meeting(&mut on, p, Some(across.as_vec()))?
                    {
                        found.reach = found.reach.max(x.distance(p));
                    }
                }
            }
        }
        if !met {
            return Ok(None);
        }
        vertices.sort_unstable();
        vertices.dedup();
        for v in vertices {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let p = vx.point();
            let mut around: Vec<FaceId> = vx
                .edges()
                .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
                .filter(|&g| g != f)
                .collect();
            around.sort_unstable();
            around.dedup();
            // a corner whose faces all stay stays
            let mut surfaces = Vec::with_capacity(around.len());
            for &g in &around {
                let (moved, s) = if let Some(s) = self.moved_beside(f, g)? {
                    // beside a face that is replaced itself, a kept one counts as still
                    (self.rides(f) || self.new.contains_key(&g), s)
                } else {
                    let own = body.face(g).ok_or_else(|| absent(g.into()))?;
                    (false, own.surface().clone())
                };
                // a face that stays is read from its own corner there, on its continuation too
                let near = if moved {
                    None
                } else {
                    self.uv_at_corner(g, v)?
                };
                surfaces.push((moved, s, near));
            }
            if !surfaces.iter().any(|(moved, ..)| *moved) {
                continue;
            }
            let mut ons: Vec<On<'_>> = surfaces
                .iter()
                .map(|(_, s, near)| On {
                    surface: s,
                    near: *near,
                })
                .collect();
            for (o, (moved, s, _)) in ons.iter_mut().zip(&surfaces) {
                if !*moved {
                    continue;
                }
                // a new plane or axial quadric's move at the vertex, certified
                let certified =
                    bound::Class::of(s).and_then(|c| bound::point_distance(p.to_vec(), &c));
                if let Some(d) = certified {
                    found.shift = found.shift.max(d);
                } else if let Some((q, _)) = self.foot_normal(o, p)? {
                    found.shift = found.shift.max(q.distance(p));
                }
            }
            let mut mine = On {
                surface: &own,
                near: if kept { self.uv_at_corner(f, v)? } else { None },
            };
            // the vertex's parameters on the kept net, Newton's start for the corners
            let own_net = net::Net::of(&own);
            if own_net.is_some() && mine.near.is_none() {
                self.foot_normal(&mut mine, p)?;
            }
            let foot = own_net.and(mine.near).map(|uv| [uv.x, uv.y]);
            for (i, ((mi, ..), oi)) in surfaces.iter().zip(&ons).enumerate() {
                for ((mj, ..), oj) in surfaces.iter().zip(&ons).skip(i + 1) {
                    if !(*mi || *mj) {
                        continue;
                    }
                    // the kept net and two planes or axial quadrics, or a plane and another
                    // net, met at the corner, certified
                    let certified = match (own_net, foot) {
                        (Some(n), Some(foot)) => self.corner(&n, foot, p, [*oi, *oj])?,
                        _ => None,
                    };
                    match certified {
                        Some(net::Corner::Within(r)) => {
                            found.reach = found.reach.max(r);
                            continue;
                        }
                        Some(net::Corner::Nowhere) => continue,
                        None => {}
                    }
                    let mut on = [mine, *oi, *oj];
                    if let Some(x) = self.meeting(&mut on, p, None)? {
                        found.reach = found.reach.max(x.distance(p));
                    }
                    mine = on[0];
                }
            }
        }
        Ok(Some(found))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn three_square_planes_meet_at_their_corner() {
        let x = three_planes([Vec3::X, Vec3::Y, Vec3::Z], [1.0, 2.0, 3.0]);
        assert_eq!(x, Some(Vec3::new(1.0, 2.0, 3.0)));
    }

    #[test]
    fn planes_within_the_tangent_angle_do_not_meet() {
        let tilt = Vec3::new(0.0, 0.03, 1.0);
        let tilt = tilt * (1.0 / tilt.length());
        assert_eq!(
            three_planes([Vec3::X, Vec3::Z, tilt], [0.0, 0.0, 1.0]),
            None
        );
    }
}
