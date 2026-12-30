// Written for solidcorex. Apache-2.0.
//! The least and the greatest angle between two faces along a whole joint ([`angle_range`],
//! [`pair_angle_range`]): what [`between_angle`](crate::between_angle) and
//! [`pair_angle`](crate::pair_angle) read at the joint's middle alone, sought from its start to
//! its end. Along a pipe that stands on a pipe, or a plate on a curved wall, the angle changes,
//! and a bead sized by its throat needs the range.
//!
//! With `o1`, `o2` the faces' unit outward normals at a place of the joint, the angle between the
//! faces there is `acos(-o1 . o2)`. A plane's, cylinder's, cone's, sphere's or torus's normal is a
//! formula of the place alone, so over any stretch of the joint the cosine and its rate are
//! enclosed from the joint's curve. A stretch that cannot hold a cosine past the best place found
//! is dropped, the others are halved, and what is left says how far off the answer can be at most
//! ([`AngleProof::Enclosed`]). A face of any other kind is read at stations and the best of them
//! refined ([`AngleProof::Sampled`]).
//!
//! The angle is read at the joint's own curve: where that lies off a face by the resolution's
//! zone, the normal is that of the face's surface nearest the curve's point.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::foot::{dropped, faces_outward, normal_at};
use crate::joints::{FaceJoint, JointError, check_parts, edge_outward, from_faces, from_read};

/// The angle between two faces at one place of their joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleAt {
    /// The angle in radians, in `(0, π)`.
    pub angle: f64,
    /// The place on the joint.
    pub point: Point3,
    /// Its parameter on the joint's curve.
    pub at: f64,
}

/// How far [`AngleRange`] can be trusted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AngleProof {
    /// Proved: nowhere on the joint is the angle below the least, or above the greatest, by more
    /// than this (radians).
    Enclosed {
        /// The most either can be off by.
        within: f64,
    },
    /// Read at stations and refined, no proof: a narrow rise between two stations is not seen.
    Sampled {
        /// The proof it owes, [`Owed::JointAngleSampled`].
        owed: Owed,
    },
}

/// The least and the greatest angle along a joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleRange {
    /// Where the faces stand closest together. Where several places share the angle, one of them.
    pub least: AngleAt,
    /// Where they stand widest apart. Where several places share the angle, one of them.
    pub greatest: AngleAt,
    /// How far the two can be off.
    pub proof: AngleProof,
}

/// The least and the greatest angle between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]`
/// along the whole of `joint`, each with its place: [`between_angle`](crate::between_angle) read
/// everywhere instead of at the middle.
///
/// # Errors
///
/// Those of [`between_angle`](crate::between_angle); [`JointError::NotJoint`] also where the
/// faces run into each other tangent, or close to nothing, somewhere along the joint;
/// [`JointError::Unread`] where a face's normal cannot be read on it.
pub fn angle_range(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    joint: &FaceJoint,
    cx: &Cx<'_>,
) -> Result<AngleRange, JointError> {
    let mut budget = cx.budget();
    check_parts(parts, faces, cx)?;
    let outward = faces_outward(parts, faces, &joint.curve, joint.interval, &mut budget, cx)
        .map_err(|e| from_faces(&e))?;
    let [a, b] = parts;
    let [f, g] = faces;
    let surface = |body: &Brep, id: FaceId| {
        body.face(id)
            .map(|face| face.surface().clone())
            .ok_or(JointError::NoFace { face: id })
    };
    let sides = [(f, surface(a, f)?), (g, surface(b, g)?)];
    Along::new(
        &joint.curve,
        joint.interval,
        &sides,
        outward,
        JointError::NotJoint,
    )
    .range(&mut budget, cx)
}

/// The least and the greatest angle between the two faces a bead on `edge` of `body` lies
/// between, along the whole edge, each with its place: [`pair_angle`](crate::pair_angle) read
/// everywhere instead of at the middle.
///
/// # Errors
///
/// Those of [`pair_angle`](crate::pair_angle); [`JointError::NotInsideCorner`] also where the
/// faces run into each other tangent, or close to nothing, somewhere along the edge.
pub fn pair_angle_range(
    body: &Brep,
    edge: EdgeId,
    pair: Option<[FaceId; 2]>,
    cx: &Cx<'_>,
) -> Result<AngleRange, JointError> {
    let mut budget = cx.budget();
    let read = edge_outward(body, edge, pair, &mut budget, cx)?;
    Along::new(
        read.curve,
        read.interval,
        &read.sides,
        read.outward,
        JointError::NotInsideCorner { edge },
    )
    .range(&mut budget, cx)
}

/// How close below the greatest cosine the search stops, where the pieces suffice.
const ACCURACY: f64 = 1e-12;

/// The most pieces a joint is cut into for one of its two ends of the range. A cosine that does
/// not change along the joint, on faces no closed form tells so, is enclosed over all of them.
const MOST_PIECES: usize = 1 << 12;

/// The stations a joint is read at before its pieces are halved, and between which a face without
/// a formula is refined.
const STATIONS: usize = 16;

/// The stations of a face without a formula.
const SAMPLED_STATIONS: usize = 256;

/// The most times a stretch between two stations is narrowed to its best place.
const NARROWINGS: usize = 60;

/// A face's unit normal as a formula of the place, up to its sense.
#[derive(Debug, Clone, Copy)]
enum Normal {
    Plane(Vec3),
    /// About an axis: `across` times the unit way off the axis plus `along` times the axis.
    Round {
        origin: Point3,
        axis: Vec3,
        across: f64,
        along: f64,
    },
    Sphere(Point3),
    Torus {
        centre: Point3,
        axis: Vec3,
        major: f64,
    },
}

/// A vector over a stretch of the joint, and its rate in the joint's parameter there.
#[derive(Debug, Clone, Copy)]
struct Moving {
    value: Vec3<Ivl>,
    rate: Vec3<Ivl>,
}

fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.x * b.x + a.y * b.y + a.z * b.z
}

fn still(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

impl Moving {
    /// Its part square to the unit `axis`.
    fn off(self, axis: Vec3) -> Self {
        let z = still(axis);
        Self {
            value: self.value - z * dot(self.value, z),
            rate: self.rate - z * dot(self.rate, z),
        }
    }

    /// Its unit direction, where its length stays clear of 0.
    fn unit(self) -> Option<Self> {
        let length = self.value.norm();
        if !length.is_finite() || length.lo <= 0.0 {
            return None;
        }
        let one = Ivl::new(-1.0, 1.0);
        let value = self.value.map(|v| (v / length).narrowed(one));
        let along = value * dot(value, self.rate);
        Some(Self {
            value,
            rate: (self.rate - along).map(|v| v / length),
        })
    }

    fn times(self, k: f64) -> Self {
        let k = Ivl::from(k);
        Self {
            value: self.value * k,
            rate: self.rate * k,
        }
    }

    fn less(self, other: Self) -> Self {
        Self {
            value: self.value - other.value,
            rate: self.rate - other.rate,
        }
    }
}

impl Normal {
    /// The formula of `surface`'s normal beside `near`; `None` for a kind without one.
    fn of(surface: &Surface, near: Point3) -> Option<Self> {
        Some(match surface {
            Surface::Plane(p) => Self::Plane(p.frame().z().as_vec()),
            Surface::Cylinder(c) => Self::Round {
                origin: c.frame().origin(),
                axis: c.frame().z().as_vec(),
                across: 1.0,
                along: 0.0,
            },
            Surface::Cone(c) => {
                let (origin, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let k = c.slope_along_z();
                // past the apex the radius counts below 0, and the way off the axis turns round
                let radius = c.radius().mm() + k * (near - origin).dot(axis);
                let across = 1.0 / (1.0 + k * k).sqrt();
                let along = if radius < 0.0 { k } else { -k } * across;
                Self::Round {
                    origin,
                    axis,
                    across,
                    along,
                }
            }
            Surface::Sphere(s) => Self::Sphere(s.frame().origin()),
            Surface::Torus(t) => Self::Torus {
                centre: t.frame().origin(),
                axis: t.frame().z().as_vec(),
                major: t.major().mm(),
            },
            // a spline, a procedural surface, or a kind added later
            _ => return None,
        })
    }

    /// The normal over a stretch where the joint's point is `point` and moves at `rate`.
    fn over(&self, point: Point3<Ivl>, rate: Vec3<Ivl>) -> Option<Moving> {
        let from = |o: Point3| Moving {
            value: point - o.map(Ivl::from),
            rate,
        };
        match *self {
            Self::Plane(n) => Some(Moving {
                value: still(n),
                rate: still(Vec3::ZERO),
            }),
            Self::Round {
                origin,
                axis,
                across,
                along,
            } => {
                let mut n = from(origin).off(axis).unit()?.times(across);
                n.value = n.value + still(axis) * Ivl::from(along);
                Some(n)
            }
            Self::Sphere(centre) => from(centre).unit(),
            Self::Torus {
                centre,
                axis,
                major,
            } => {
                let q = from(centre);
                q.less(q.off(axis).unit()?.times(major)).unit()
            }
        }
    }
}

/// A joint and the two faces' outward normals along it.
struct Along<'a> {
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    sides: &'a [(FaceId, Surface); 2],
    /// The faces' outward normals at the joint's middle.
    outward: [Vec3; 2],
    /// What faces that run into each other are refused as.
    tangent: JointError,
}

/// A stretch of the joint, and the most its cosine (or the cosine's opposite) can be there.
struct Piece {
    most: f64,
    lo: f64,
    hi: f64,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    fn cmp(&self, other: &Self) -> Ordering {
        // among equals the first along the joint, so the order never depends on the heap
        self.most
            .total_cmp(&other.most)
            .then(other.lo.total_cmp(&self.lo))
    }
}

/// The best place an end of the range was found at.
#[derive(Clone, Copy)]
struct Best {
    at: f64,
    cosine: f64,
    /// How far past `cosine` the true end can lie.
    past: f64,
}

/// The two faces' normals as formulas, each times the sign that turns it outward.
type Formulas = [(Normal, f64); 2];

impl<'a> Along<'a> {
    fn new(
        curve: &'a Curve,
        interval: Extent1d,
        sides: &'a [(FaceId, Surface); 2],
        outward: [Vec3; 2],
        tangent: JointError,
    ) -> Self {
        Self {
            curve,
            lo: interval.min(),
            hi: interval.max(),
            sides,
            outward,
            tangent,
        }
    }

    fn station(&self, i: usize, of: usize) -> f64 {
        if i == of {
            self.hi
        } else {
            self.lo + (self.hi - self.lo) * (i as f64 / of as f64)
        }
    }

    fn range(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<AngleRange, JointError> {
        if let Some(faces) = self.formulas()
            && let Some(ends) = self.enclosed(&faces, budget, cx)?
        {
            return self.answer(ends, true);
        }
        self.answer(self.sampled(budget, cx)?, false)
    }

    /// The range from its two ends: the greatest cosine is the least angle.
    fn answer(&self, [most, least]: [Best; 2], proved: bool) -> Result<AngleRange, JointError> {
        let angle = |cosine: f64| fmath::acos(cosine.clamp(-1.0, 1.0));
        let place = |b: Best| AngleAt {
            angle: angle(b.cosine),
            point: self.curve.point(b.at),
            at: b.at,
        };
        let (low, high) = (place(most), place(least));
        let (floor, ceiling) = (
            angle((most.cosine + most.past).next_up()),
            angle((least.cosine - least.past).next_down()),
        );
        if floor <= EFF_ZERO_RAD || ceiling >= core::f64::consts::PI - EFF_ZERO_RAD {
            return Err(self.tangent);
        }
        // each arc cosine is within an ulp of its own, all below 2^-51
        let within = (low.angle - floor).max(ceiling - high.angle) + 4.0 * f64::EPSILON;
        Ok(AngleRange {
            least: low,
            greatest: high,
            proof: if proved {
                AngleProof::Enclosed { within }
            } else {
                AngleProof::Sampled {
                    owed: Owed::JointAngleSampled,
                }
            },
        })
    }

    /// Both faces' normals as formulas turned outward; `None` where one has none, or it does not
    /// follow the outward normal at the middle.
    fn formulas(&self) -> Option<Formulas> {
        let middle = self.curve.point(0.5 * (self.lo + self.hi));
        let one = |(_, surface): &(FaceId, Surface), out: Vec3| {
            let n = Normal::of(surface, middle)?;
            let here = n.over(middle.map(Ivl::from), still(Vec3::ZERO))?.value;
            let d = here.map(Ivl::mid).dot(out);
            (d.abs() > 0.5).then_some((n, if d < 0.0 { -1.0 } else { 1.0 }))
        };
        let [a, b] = self.sides;
        let [o1, o2] = self.outward;
        Some([one(a, o1)?, one(b, o2)?])
    }

    /// The angle's cosine over `[a, b]`; a point where the two are one. The whole line where a
    /// normal is not enclosed.
    fn cosine(&self, faces: &Formulas, a: f64, b: f64) -> Ivl {
        let here = |t: f64| {
            let p = self.curve.point_over(Ivl::from(t));
            Self::product(faces, p, still(Vec3::ZERO)).map(|c| c.0)
        };
        if a >= b {
            return here(a).unwrap_or_else(Ivl::whole);
        }
        let j = self.curve.enclose_jet_over(a, b);
        let [d] = j.d;
        let Some((over, rate)) = Self::product(faces, j.point, d) else {
            return Ivl::whole();
        };
        // the mean value theorem about the middle
        let m = 0.5 * (a + b);
        match here(m) {
            Some(c) => over.narrowed(c + rate * (Ivl::new(a, b) - Ivl::from(m))),
            None => over,
        }
    }

    /// `-o1 . o2` and its rate where the joint's point is `point`, moving at `rate`.
    fn product(faces: &Formulas, point: Point3<Ivl>, rate: Vec3<Ivl>) -> Option<(Ivl, Ivl)> {
        let &[(n1, s1), (n2, s2)] = faces;
        let sign = Ivl::from(-s1 * s2);
        let (value, slope) = match (n1, n2) {
            (Normal::Plane(n), round @ Normal::Round { axis, along, .. })
            | (round @ Normal::Round { axis, along, .. }, Normal::Plane(n)) => {
                // the plane's normal split along the round face's axis and across it: only the
                // part across meets a normal that turns, and it is 0 on a square stand
                let (z, n) = (still(axis), still(n));
                let up = dot(n, z);
                let across = n - z * up;
                let turning = round.over(point, rate)?;
                let fixed = up * Ivl::from(along);
                (
                    fixed + dot(across, turning.value),
                    dot(across, turning.rate),
                )
            }
            _ => {
                let (a, b) = (n1.over(point, rate)?, n2.over(point, rate)?);
                (
                    dot(a.value, b.value),
                    dot(a.rate, b.value) + dot(a.value, b.rate),
                )
            }
        };
        Some(((value * sign).narrowed(Ivl::new(-1.0, 1.0)), slope * sign))
    }

    /// Both ends proved; `None` where the pieces do not enclose the cosine.
    fn enclosed(
        &self,
        faces: &Formulas,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[Best; 2]>, JointError> {
        let Some(most) = self.most(faces, 1.0, budget, cx)? else {
            return Ok(None);
        };
        let Some(mut least) = self.most(faces, -1.0, budget, cx)? else {
            return Ok(None);
        };
        least.cosine = -least.cosine;
        Ok(Some([most, least]))
    }

    /// Where `sign` times the cosine is greatest, and how far past it the true greatest can lie:
    /// the piece that can hold the most is halved until none can hold more than [`ACCURACY`] past
    /// the best place, or there are [`MOST_PIECES`].
    fn most(
        &self,
        faces: &Formulas,
        sign: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Best>, JointError> {
        let turned = Ivl::from(sign);
        let value = |a: f64, b: f64| self.cosine(faces, a, b) * turned;
        let mut best = Best {
            at: self.lo,
            cosine: f64::NEG_INFINITY,
            past: 0.0,
        };
        // the least the best place's own value can be: what a piece has to pass
        let mut sure = f64::NEG_INFINITY;
        let mut read = |t: f64, best: &mut Best| {
            let v = value(t, t);
            if v.is_finite() && v.lo > sure {
                sure = v.lo;
                best.at = t;
                best.cosine = v.mid();
            }
            sure
        };
        let mut pieces = BinaryHeap::with_capacity(2 * STATIONS);
        read(self.lo, &mut best);
        for i in 0..STATIONS {
            budget.charge(1).map_err(JointError::Exhausted)?;
            let (lo, hi) = (self.station(i, STATIONS), self.station(i + 1, STATIONS));
            read(hi, &mut best);
            pieces.push(Piece {
                most: value(lo, hi).hi,
                lo,
                hi,
            });
        }
        for _ in 0..MOST_PIECES {
            let Some(top) = pieces.peek() else { break };
            let (most, lo, hi) = (top.most, top.lo, top.hi);
            let m = 0.5 * (lo + hi);
            if most <= read(m, &mut best) + ACCURACY || m <= lo || m >= hi {
                break;
            }
            cx.stop.check().map_err(|_| JointError::Stopped)?;
            budget.charge(1).map_err(JointError::Exhausted)?;
            pieces.pop();
            for (lo, hi) in [(lo, m), (m, hi)] {
                pieces.push(Piece {
                    most: value(lo, hi).hi.min(most),
                    lo,
                    hi,
                });
            }
        }
        let most = pieces.peek().map_or(f64::INFINITY, |p| p.most);
        best.past = (Ivl::from(most) - Ivl::from(best.cosine)).hi.max(0.0);
        Ok((best.cosine.is_finite() && best.past.is_finite()).then_some(best))
    }

    /// Both ends read at stations, the best of each narrowed between its neighbours.
    fn sampled(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<[Best; 2], JointError> {
        let mut near = [None; 2];
        let middle = 0.5 * (self.lo + self.hi);
        let (_, signs) = self.read(middle, None, &mut near, budget, cx)?;
        let mut at = |t: f64, budget: &mut Budget| {
            self.read(t, Some(signs), &mut near, budget, cx)
                .map(|(cosine, _)| cosine)
        };
        let mut read = Vec::with_capacity(SAMPLED_STATIONS + 1);
        for i in 0..=SAMPLED_STATIONS {
            let t = self.station(i, SAMPLED_STATIONS);
            read.push((t, at(t, budget)?));
        }
        let mut end = |sign: f64| {
            let mut best = (0, self.lo, f64::NEG_INFINITY);
            for (i, &(t, cosine)) in read.iter().enumerate() {
                if sign * cosine > best.2 {
                    best = (i, t, sign * cosine);
                }
            }
            let (i, mut t, mut most) = best;
            let mut lo = self.station(i.saturating_sub(1), SAMPLED_STATIONS);
            let mut hi = self.station((i + 1).min(SAMPLED_STATIONS), SAMPLED_STATIONS);
            for _ in 0..NARROWINGS {
                let third = (hi - lo) / 3.0;
                let (a, b) = (lo + third, hi - third);
                if a <= lo || b >= hi || a >= b {
                    break;
                }
                let (va, vb) = (sign * at(a, budget)?, sign * at(b, budget)?);
                for (x, v) in [(a, va), (b, vb)] {
                    if v > most {
                        (t, most) = (x, v);
                    }
                }
                if va < vb {
                    lo = a;
                } else {
                    hi = b;
                }
            }
            Ok(Best {
                at: t,
                cosine: sign * most,
                past: 0.0,
            })
        };
        Ok([end(1.0)?, end(-1.0)?])
    }

    /// The cosine at `t` from both surfaces' own normals there, each times its sign in `signs`
    /// (read against the outward normals when not given, and returned), the feet found from `near`
    /// and left there.
    fn read(
        &self,
        t: f64,
        signs: Option<[f64; 2]>,
        near: &mut [Option<Point2>; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(f64, [f64; 2]), JointError> {
        cx.stop.check().map_err(|_| JointError::Stopped)?;
        budget.charge(1).map_err(JointError::Exhausted)?;
        let p = self.curve.point(t);
        let mut normal = |i: usize, (face, surface): &(FaceId, Surface)| {
            let start = near.get(i).copied().flatten();
            let unread = JointError::Unread { face: *face };
            let uv = dropped(surface, p, start, budget, cx)
                .map_err(|e| from_read(&e, *face))?
                .ok_or(unread)?;
            if let Some(slot) = near.get_mut(i) {
                *slot = Some(uv);
            }
            normal_at(surface, uv).ok_or(unread)
        };
        let [a, b] = self.sides;
        let (n1, n2) = (normal(0, a)?, normal(1, b)?);
        let [o1, o2] = self.outward;
        let toward = |n: Vec3, o: Vec3| if n.dot(o) < 0.0 { -1.0 } else { 1.0 };
        let signs = signs.unwrap_or_else(|| [toward(n1, o1), toward(n2, o2)]);
        let [s1, s2] = signs;
        let cosine = -(s1 * s2) * n1.dot(n2);
        if cosine.is_finite() {
            Ok((cosine, signs))
        } else {
            Err(JointError::Unread { face: a.0 })
        }
    }
}
