// Written for solidcorex. Apache-2.0.
//! A chamfer's offsets on faces that bend in the section (row `PF2094`, the pin's #25592,
//! `blend/chamfer_section.rs`): the offsets `r_1`, `r_2` whose point has its feet at the asked
//! setbacks, each measured from the edge along the face's own curve, in the plane square to
//! the edge (ruling D59).
//!
//! [`crate::size`] reads a chamfer's sizes on two straight sections (the supports' tangent
//! lines), so a face that bends in the plane square to the edge (a sphere meeting a cylinder,
//! a cylinder meeting a plane along its axis) puts the feet of those offsets at the wrong
//! distances. Here each support is the circle of its normal curvature at the edge, which is
//! the section itself only where the section is a circle or a line (the caller decides that,
//! `crate::trace`'s chain pass, from the supports' exact class). A setback is the distance
//! from the edge to its foot along the face's section (Brett's ruling D59, row `PF5783`: the
//! foot is `d` of arc round the circle from the edge, as a chamfer held from the edge measures
//! it on any face, `scx_surface::blend::Size::Chords`; on a straight face the straight
//! distance). The pin measures it as the straight line from the edge (a chord of the circle,
//! `2 asin(kappa d / 2) / kappa` of arc round), docs/12 `chamfer-section-chord-setback`. An
//! angle is the angle between the chamfer's line and the tangent of the face the distance is
//! on, at that distance's foot. The feet are `F_i = C_i(s_i)` with the offsets' point
//! `P = F_i + r_i m_i(s_i)`, `m_i` the circle's normal towards its centre: two equations for
//! two offsets, solved exactly.
//!
//! Sizes with no chamfer on that section (an angle's line that misses the other face,
//! distances whose feet leave the wedge, an offset of 0 or a negative one past its face's
//! centre of curvature, offsets whose setbacks on the straight section fold at the wedge) are
//! not refused here: [`Section::NoChamfer`] says so, and [`measured`] reads the size on the
//! straight section instead, as the pin does (row `PF3040`), unless a face that bends away is in
//! the way of the line asked ([`blocked_by`]) and the straight section's chamfer lands on that
//! face all the same: then it is refused as larger than that face (row `PF4822`, the pin's
//! `face_reaches` and `larger_than_face`, #31445).
//!
//! The pin's chord size (`ChamferSize::Chord`, reached only from its SMLib records) has no
//! scx size and is not ported.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::invert::Foot;
use scx_num::predicates::cross_is_zero;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Section as Profile, Side};
use scx_surface::{
    Aim, Definition, GapError, Short, StandIn, Surface, SurfaceError, curve_surface_gap,
};

use crate::TraceError;
use crate::chain::{Measured, Reading, curvature_vector, solid_on};
use crate::closed::Rims;
use crate::size::{Chamfer, Size, SizeError};

/// A support's curvature in the section below which the face counts as straight there (the
/// pin's `chamfer_section::STRAIGHT`).
pub(crate) const STRAIGHT: f64 = 1e-12;

/// A chamfer's size in the section, the first along support 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Asked {
    /// The distances from the edge to the feet along supports 1 and 2 (ruling D59).
    Distances([f64; 2]),
    /// The distance to the foot along support 1, and the chamfer's angle (radians) to
    /// support 1's tangent there.
    DistanceAngle { distance: f64, angle: f64 },
}

impl Asked {
    /// The size's first distance.
    fn first(self) -> f64 {
        match self {
            Self::Distances([d, _]) | Self::DistanceAngle { distance: d, .. } => d,
        }
    }

    /// The size with its distances times `s`, its angle kept.
    fn scaled(self, s: f64) -> Self {
        match self {
            Self::Distances(d) => Self::Distances(d.map(|x| x * s)),
            Self::DistanceAngle { distance, angle } => Self::DistanceAngle {
                distance: distance * s,
                angle,
            },
        }
    }
}

/// What the exact section gives for a chamfer's sizes ([`offsets`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Section {
    /// The offsets `r_1`, `r_2` of the chamfer, the first off support 1, the straight
    /// distances from the edge to the feet on each, and the feet in the section's frame
    /// (`x` into support 1, `y` square to it towards support 2).
    Fits {
        offsets: [f64; 2],
        setbacks: [f64; 2],
        feet: [Vec2; 2],
    },
    /// No chamfer of these sizes on the section, and why.
    NoChamfer(&'static str),
}

/// One support in the section plane: the edge at the origin, `t` the unit direction into the
/// face, `m` the unit direction towards the other face, `kappa` how far the face bends
/// towards `m` (1/length, negative away from it).
#[derive(Clone, Copy)]
struct Support {
    t: Vec2,
    m: Vec2,
    kappa: f64,
}

impl Support {
    /// The point at arc length `s` along the face from the edge.
    fn point(&self, s: f64) -> Vec2 {
        let k = self.kappa;
        let (along, towards) = if k.abs() < STRAIGHT {
            (s, 0.5 * k * s * s)
        } else {
            // 1 - cos(ks) as 2 sin^2(ks / 2): no cancellation for a small bend
            let half = fmath::sin(0.5 * k * s);
            (fmath::sin(k * s) / k, 2.0 * half * half / k)
        };
        self.t * along + self.m * towards
    }

    /// The face's unit tangent at arc length `s`, pointing away from the edge.
    fn tangent(&self, s: f64) -> Vec2 {
        let (sn, c) = fmath::sin_cos(self.kappa * s);
        self.t * c + self.m * sn
    }

    /// The face's unit normal towards its centre of curvature (towards `m` for a straight
    /// face) at arc length `s`.
    fn inward(&self, s: f64) -> Vec2 {
        let (sn, c) = fmath::sin_cos(self.kappa * s);
        self.m * c - self.t * sn
    }

    /// The arc length along the face to the foot of the setback `d`: `d` itself, the distance
    /// along the face's section from the edge (ruling D59, row `PF5783`), or `None` where that
    /// runs past half the face's circle (`|kappa| d > pi`: past the point farthest from the
    /// edge, the foot would come back towards it).
    fn arc_at(&self, d: f64) -> Option<f64> {
        // at half the circle itself the product may round a few ulps past pi
        (self.kappa.abs() * d <= core::f64::consts::PI * (1.0 + 4.0 * f64::EPSILON)).then_some(d)
    }

    /// The arc length of the point `p` on the face's circle (from the edge), or `None` where
    /// it falls behind the edge.
    fn arc_of(&self, p: Vec2) -> Option<f64> {
        let k = self.kappa;
        let (x, y) = (p.dot(self.t), p.dot(self.m));
        let s = if k.abs() < STRAIGHT {
            x
        } else {
            fmath::atan2(k * x, 1.0 - k * y) / k
        };
        (s.is_finite() && s > 0.0).then_some(s)
    }

    /// The unit direction of the chamfer's line from the foot at arc length `s`, at `angle`
    /// (radians) from the face's tangent back towards the edge.
    fn leaving(&self, s: f64, angle: f64) -> Vec2 {
        let (sa, ca) = fmath::sin_cos(angle);
        self.inward(s) * sa - self.tangent(s) * ca
    }

    /// Whether the line from `p`, on the other face, to the foot `d` along this face from the
    /// edge runs through this face, which bends away from that one: the foot lies past the
    /// last point of the face seen from `p`, or `d` runs past half the face's circle.
    fn cuts(&self, p: Vec2, d: f64) -> bool {
        self.arc_at(d).is_none_or(|s| {
            // `inward` is towards the other face, out of this one
            (p - self.point(s)).dot(self.inward(s)) < 0.0
        })
    }
}

/// The two supports of a wedge `wedge` between them, whose faces bend towards the other face
/// by `kappa`.
fn supports(wedge: f64, kappa: [f64; 2]) -> [Support; 2] {
    let (s, c) = fmath::sin_cos(wedge);
    [
        Support {
            t: Vec2::new(1.0, 0.0),
            m: Vec2::new(0.0, 1.0),
            kappa: kappa[0],
        },
        Support {
            t: Vec2::new(c, s),
            m: Vec2::new(s, -c),
            kappa: kappa[1],
        },
    ]
}

/// The offsets `r_a`, `r_b` of the point that stands off `a` and `b` at the feet `fa`, `fb`
/// (arc lengths): `F_a + r_a m_a = F_b + r_b m_b`, `m` each face's normal at its foot (the
/// pin's `stand_off`, #33301).
fn stand_off(a: &Support, b: &Support, fa: f64, fb: f64) -> Result<[f64; 2], &'static str> {
    let (ma, mb) = (a.inward(fa), b.inward(fb));
    // r_a m_a - r_b m_b = F_b - F_a
    let rhs = b.point(fb) - a.point(fa);
    let det = -ma.cross(mb);
    // the pin's own bound on the 2x2 determinant of two unit normals
    if !(det.is_finite() && det.abs() > 1e-12) {
        return Err("the chamfer's normals at its feet are parallel");
    }
    Ok([-rhs.cross(mb) / det, ma.cross(rhs) / det])
}

/// The offsets of the point that stands off `a` and `b` at the feet `fa`, `fb` (arc lengths),
/// at a wedge whose sine and cosine are `(s, c)`.
fn offsets_at(a: &Support, b: &Support, fa: f64, fb: f64, (s, c): (f64, f64)) -> Section {
    let (pa, pb) = (a.point(fa), b.point(fb));
    let [ra, rb] = match stand_off(a, b, fa, fb) {
        Ok(r) => r,
        Err(why) => return Section::NoChamfer(why),
    };
    // An offset may be negative (the pin's #33253): the point stands off that face on its far
    // side (a bored ball's rim chamfered 1 on the ball and 2 down the bore puts it inside the
    // bore), and its foot there is still the nearest point of the face's circle while the point
    // has not passed that circle's centre, `1 - kappa r > 0` (always on a straight face, and on
    // one that bends towards the other face). A positive offset is taken as before.
    let stands_off = |f: &Support, r: f64| r > 0.0 || (r < 0.0 && 1.0 - f.kappa * r > 0.0);
    if !(ra.is_finite() && rb.is_finite() && stands_off(a, ra) && stands_off(b, rb)) {
        return Section::NoChamfer(
            "the chamfer's distances fold on the faces' curves: its feet leave the wedge",
        );
    }
    // the offsets are read again as the setbacks on the straight section that give them
    // (`crate::size`): past a right angle one of them can fall to 0 or below, and no chamfer
    // of the edge's kind holds those offsets
    let held = [(rb + ra * c) / s, (ra + rb * c) / s];
    if !held.iter().all(|d| d.is_finite() && *d > 0.0) {
        return Section::NoChamfer(
            "the chamfer's offsets put a setback on the straight section behind the edge",
        );
    }
    Section::Fits {
        offsets: [ra, rb],
        setbacks: [pa.length(), pb.length()],
        feet: [pa, pb],
    }
}

/// Whether another point stands off `a` and `b` by the same offsets as the point `r_a` off `a` at
/// the foot `fa` (an arc length), nearer the edge, or so near as far that rounding of the
/// comparison hides which (row `PF9405`). A curve at a constant distance from a circle is a
/// circle and from a line a line, so two of them meet in two points, each the other's mirror
/// image in the line through the circles' centres, or square to the line through the circle's
/// centre. The offsets alone do not say which is meant, and a solve started at the edge finds the
/// nearer: two arcs of 2 that meet at the edge cross again 5.136 of arc on, and the offsets of
/// the feet 5 round them are those of the feet 0.136 round.
///
/// With `(s, c)` the wedge's sine and cosine and `k_a`, `k_b` the bends, the mirror is
/// `n . x = s`, `n = (k_b + k_a c, k_a s)` in `a`'s frame (either centre put in shows it, and a bend
/// of 0 gives a line's), and the point `p` is farther than its image by
/// `4 s (n . p - s) / |n|^2` in the square. So `n . p` is held against `s`: no centre is formed,
/// which may be so far off that the point's own place is lost in it.
fn twin_nearer(a: &Support, b: &Support, fa: f64, ra: f64) -> bool {
    // each bend as it is: `Support::point` keeps one under `STRAIGHT` too, and a long foot is moved by
    // it more than rounding hides
    let (ka, kb) = (a.kappa, b.kappa);
    if ka == 0.0 && kb == 0.0 {
        return false;
    }
    let p = a.point(fa) + a.inward(fa) * ra;
    let (x, y) = (p.dot(a.t), p.dot(a.m));
    let (s, c) = (a.t.cross(b.t), a.t.dot(b.t));
    let past = (kb + ka * c) * x + ka * s * y - s;
    // what comparing the point as computed may be off by: a few roundings of each term, the wedge's
    // own among them. It does not enclose the solve that gave `ra`, ill set where the normals at the
    // feet are near parallel
    let unclear = 16.0 * f64::EPSILON * (1.0 + (ka.abs() + kb.abs()) * (x.abs() + y.abs()));
    past > -unclear
}

/// Whether the chamfer of `distance` along the first face, at `angle` to it, is the one pair of
/// offsets its feet on the faces' curves have: there is one, it belongs to no feet nearer the edge
/// ([`twin_nearer`]), and the straight section it is read back on holds the angle.
pub(crate) fn offsets_hold_angle(wedge: f64, kappa: [f64; 2], distance: f64, angle: f64) -> bool {
    angle + wedge < core::f64::consts::PI
        && angle_twinned(wedge, kappa, distance, angle) == Some(false)
}

/// Whether the offsets of that chamfer belong to feet nearer the edge too; `None` where it has none.
fn angle_twinned(wedge: f64, kappa: [f64; 2], distance: f64, angle: f64) -> Option<bool> {
    let asked = Asked::DistanceAngle { distance, angle };
    let Section::Fits {
        offsets: [ra, _], ..
    } = offsets(wedge, kappa, asked)
    else {
        return None;
    };
    let [a, b] = supports(wedge, kappa);
    Some(twin_nearer(&a, &b, distance, ra))
}

/// The arc length along `b` where the ray from `from` along the unit `dir` meets it first.
fn ray_meets(b: &Support, from: Vec2, dir: Vec2) -> Option<f64> {
    let k = b.kappa;
    // the pin's own bounds on a parallel ray and on a root at the ray's start
    if k.abs() < STRAIGHT {
        let denom = dir.cross(b.t);
        if denom.abs() < 1e-14 {
            return None;
        }
        let lambda = -from.cross(b.t) / denom;
        return (lambda > 0.0)
            .then(|| b.arc_of(from + dir * lambda))
            .flatten();
    }
    let centre = b.m * (1.0 / k);
    let radius = 1.0 / k.abs();
    let w = from - centre;
    let half = dir.dot(w);
    let disc = half * half - (w.dot(w) - radius * radius);
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    let root = disc.sqrt();
    let (lo, hi) = (-half - root, -half + root);
    [lo, hi]
        .into_iter()
        .filter(|l| *l > 1e-14)
        .find_map(|l| b.arc_of(from + dir * l))
}

/// The offsets of a chamfer of size `asked` between supports of wedge `wedge` (radians, in
/// `(0, pi)`) that bend towards the other face by `kappa` (1/length, per support), the first
/// size along support 1 (module docs). The caller has read the sizes positive and finite.
pub(crate) fn offsets(wedge: f64, kappa: [f64; 2], asked: Asked) -> Section {
    const PAST_HALF_ITS_CIRCLE: &str = "a setback runs past half the face's circle";
    if !(wedge.is_finite() && wedge > 0.0 && wedge < core::f64::consts::PI) {
        return Section::NoChamfer("the wedge is not between 0 and pi");
    }
    let [a, b] = supports(wedge, kappa);
    let (fa, fb) = match asked {
        Asked::Distances([da, db]) => match (a.arc_at(da), b.arc_at(db)) {
            (Some(fa), Some(fb)) => (fa, fb),
            _ => return Section::NoChamfer(PAST_HALF_ITS_CIRCLE),
        },
        Asked::DistanceAngle { distance, angle } => {
            let Some(fa) = a.arc_at(distance) else {
                return Section::NoChamfer(PAST_HALF_ITS_CIRCLE);
            };
            let Some(fb) = ray_meets(&b, a.point(fa), a.leaving(fa, angle)) else {
                return Section::NoChamfer("the chamfer's line does not meet the other face");
            };
            (fa, fb)
        }
    };
    if !(fa.is_finite() && fb.is_finite() && fa > 0.0 && fb > 0.0) {
        return Section::NoChamfer("a setback is not positive");
    }
    offsets_at(&a, &b, fa, fb, fmath::sin_cos(wedge))
}

/// The offsets of a knife edge's chamfer of distances `[d_1, d_2]` (the first along support
/// 1), whose faces are tangent along the edge and fold back on each other (no wedge), each
/// bending towards the other by `kappa` (1/length, per support; they differ, or the faces would
/// not part): the pin's `chamfer_section::knife` (#33301). Each distance runs from the edge to
/// its foot along its face, as on any other edge (ruling D59), so the chamfer is the line
/// between those feet; the offsets are those of the point that stands off both faces' curves
/// at the feet (as [`offsets`]).
///
/// [`Section::NoChamfer`] where a distance runs past half its face's circle, or where the point does
/// not stand off both faces on their material side (an offset not positive: the feet cross).
/// There is no straight section to measure the size on instead: the caller refuses it. The
/// caller has read the distances positive and finite.
pub(crate) fn knife(kappa: [f64; 2], distances: [f64; 2]) -> Section {
    // the wedge of 0: both faces leave the edge along `t`, each bending towards the other
    let [a, b] = supports(0.0, kappa);
    let [da, db] = distances;
    let (Some(fa), Some(fb)) = (a.arc_at(da), b.arc_at(db)) else {
        return Section::NoChamfer("a setback runs past half the face's circle");
    };
    match stand_off(&a, &b, fa, fb) {
        Ok([ra, rb]) if ra.is_finite() && rb.is_finite() && ra > 0.0 && rb > 0.0 => {
            let (pa, pb) = (a.point(fa), b.point(fb));
            Section::Fits {
                offsets: [ra, rb],
                setbacks: [pa.length(), pb.length()],
                feet: [pa, pb],
            }
        }
        Ok(_) => Section::NoChamfer(
            "the knife edge's chamfer would stand off a face on its far side: its feet cross",
        ),
        Err(why) => Section::NoChamfer(why),
    }
}

/// A knife edge's chamfer `size` on edge `e`, read at `r` (a cusp: the faces leave the edge
/// together and part to second order, `crate::chain::decide_sides`), measured along its
/// faces from the edge as on any other edge ([`knife`]; the pin's `knife_bends` and
/// `FilletSession::knife_offsets`, #33301): the definition's offsets, in the reading's face
/// order, with the straight distances to their feet. Each face's bend is its normal curvature
/// in the section towards the other face, along their shared normal line.
///
/// Where the faces' section is exactly a circle or a line on each ([`sections_exact`]), a
/// foot is a point of its face, and one off its face (past its end) is no foot; elsewhere only
/// the reach of the face's circle is checked, as the pin's.
///
/// # Errors
///
/// [`TraceError::KnifeEdge`] for a size a knife edge has no chamfer of: an angle, offsets,
/// a round, distances whose feet cross ([`knife`]), or faces that do not part to second order
/// (the pin's `ChamferSizeInvalid`); [`SizeError::NotPositive`] and [`SizeError::NotAlong`]
/// for distances not positive or along neither face; [`SizeError::ChamferThroughFace`] naming
/// the face a distance has no foot on, past half its circle or past its end (the
/// pin's `larger_than_face`, `NoRoom(RailLeavesFace)`), or the one in the way ([`in_the_way`]); [`TraceError::NotTwoFaces`] and
/// [`TraceError::NoFoot`] where a face or its curvature does not read; and the budget's and
/// stop's causes.
///
/// [`sections_exact`]: scx_surface::blend::sections_exact
pub(crate) fn knife_at(
    body: &Brep,
    e: EdgeId,
    r: &Reading,
    size: &Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<crate::size::AtWedge, TraceError> {
    let refuse = |cause| TraceError::Size { edge: e, cause };
    let knife_edge = TraceError::KnifeEdge { edge: e };
    let Size::Chamfer(chamfer) = *size else {
        return Err(knife_edge);
    };
    let positive = |l: Length| {
        let x = l.mm();
        if x.is_finite() && x > 0.0 {
            Ok(x)
        } else {
            Err(refuse(SizeError::NotPositive { size: l }))
        }
    };
    // the distances in the reading's face order
    let distances = match chamfer {
        Chamfer::Equal(d) => {
            let d = positive(d)?;
            [d, d]
        }
        Chamfer::Distances {
            first,
            second,
            along,
        } => {
            let (first, second) = (positive(first)?, positive(second)?);
            match r.faces {
                [f, _] if f == along => [first, second],
                [_, f] if f == along => [second, first],
                _ => {
                    return Err(refuse(SizeError::NotAlong {
                        edge: e,
                        face: along,
                    }));
                }
            }
        }
        // an angle has no wedge to be read at; offsets are no distances from the edge
        Chamfer::DistanceAngle { .. } | Chamfer::Offsets { .. } => return Err(knife_edge),
    };
    let mut surfaces = [None; 2];
    let mut kn = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (((slot, k), face), (uv, b)) in surfaces
        .iter_mut()
        .zip(&mut kn)
        .zip(r.faces)
        .zip(r.uv.into_iter().zip(r.into))
    {
        let s = body
            .face(face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        *k = curvature_vector(s, uv, b).ok_or(TraceError::NoFoot { edge: e, face })?;
        *slot = Some(s);
    }
    // the faces share a normal line at the edge; the second rises off the first by
    // `(k_1 - k_0) . n s^2 / 2` along it, the side the faces part to (the pin's `knife_bends`)
    let [n0, _] = r.n;
    let [k0, k1] = kn;
    let parting = (k1 - k0).dot(n0);
    if !(parting.is_finite() && parting.abs() > STRAIGHT) {
        return Err(knife_edge);
    }
    let towards = [n0 * parting.signum(), n0 * -parting.signum()];
    let kappa = [k0.dot(towards[0]), k1.dot(towards[1])];
    // where the section is exactly a circle or a line on each face, the feet are points of the
    // faces themselves, and one past its face's end is no foot of that face; elsewhere the
    // faces' circles at the edge stand for them, and only their reach is checked
    let exact = match surfaces {
        [Some(s0), Some(s1)] => scx_surface::blend::sections_exact([s0, s1], [r.p, r.p]),
        _ => false,
    };
    for (((face, into), m), (k, d)) in r
        .faces
        .into_iter()
        .zip(r.into)
        .zip(towards)
        .zip(kappa.into_iter().zip(distances))
    {
        let own = Support {
            t: Vec2::new(1.0, 0.0),
            m: Vec2::new(0.0, 1.0),
            kappa: k,
        };
        let through = refuse(SizeError::ChamferThroughFace {
            edge: e,
            face,
            fits: None,
        });
        let Some(s) = own.arc_at(d) else {
            return Err(through);
        };
        if exact {
            let f = own.point(s);
            let point = r.p + into * f.x + m * f.y;
            let on =
                scx_bodyq::face_contains(body, face, point, budget, stop).map_err(|cause| {
                    match cause {
                        scx_bodyq::BodyqError::Cancelled => TraceError::Stopped,
                        scx_bodyq::BodyqError::Exhausted { limit } => {
                            TraceError::Exhausted(scx_num::budget::Exhausted { limit })
                        }
                        _ => TraceError::NoFoot { edge: e, face },
                    }
                })?;
            if !on {
                return Err(through);
            }
        }
    }
    match knife(kappa, distances) {
        Section::Fits {
            offsets, setbacks, ..
        } => {
            // the material lies between the faces, or the void does
            let between = if parting > 0.0 {
                Side::Front
            } else {
                Side::Back
            };
            if let Some(on) = in_the_way(
                &supports(0.0, kappa),
                Asked::Distances(distances),
                solid_on(body, r.faces[0], between),
            ) {
                let [f0, f1] = r.faces;
                let face = if on == 0 { f0 } else { f1 };
                return Err(refuse(SizeError::ChamferThroughFace {
                    edge: e,
                    face,
                    fits: None,
                }));
            }
            Ok(crate::size::AtWedge {
                size: scx_surface::blend::Size::Offsets(offsets.map(Length::from_mm)),
                offsets,
                setbacks,
            })
        }
        Section::NoChamfer(_) => Err(knife_edge),
    }
}

/// The support (0 or 1, the size's first along 0) a chamfer of `asked` may not run through,
/// though both its feet stand on the faces' curves: one that bends away from the other, whose
/// foot lies past the last point seen from the other foot. The line meets it on the way and runs
/// behind it for the last stretch.
///
/// Brett's ruling D107 (row `PF5108`): a chamfer that cuts the solid between the faces (`cut`,
/// a convex edge) is refused there, as it would fill that stretch of a hollow; one that fills
/// the void between them shaves the stretch off the face it replaces. The line is on the far
/// side of that face only from where it meets it to the foot, a circle and a line meeting
/// twice, so a fill takes off one sliver beside its own foot. An angle's foot is the first point
/// its line meets, and its line leaves its own face at that angle: nothing is in its way.
fn in_the_way(supports: &[Support; 2], asked: Asked, cut: bool) -> Option<usize> {
    let Asked::Distances([da, db]) = asked else {
        return None;
    };
    if !cut {
        return None;
    }
    let [a, b] = supports;
    let foot = |f: &Support, d| f.arc_at(d).map(|s| f.point(s));
    let (pa, pb) = (foot(a, da)?, foot(b, db)?);
    let past = |f: &Support, p, d| f.kappa < -STRAIGHT && f.cuts(p, d);
    if past(a, pb, da) {
        Some(0)
    } else {
        past(b, pa, db).then_some(1)
    }
}

/// The support (0 or 1, the size's first along 0) that is in the way of a chamfer of `asked`
/// (the pin's `chamfer_section::blocked_by`, #31445): a face that bends away from the other
/// one, where the chamfer's line would run through it before its foot there (a ring on a
/// plate, chamfered wider than the line that touches its tube). `None` where no face is in the
/// way: there the sizes with no chamfer on the exact section are read on the straight section.
fn blocked_by(wedge: f64, kappa: [f64; 2], asked: Asked) -> Option<usize> {
    let [a, b] = &supports(wedge, kappa);
    let bends_away = |f: &Support| f.kappa < -STRAIGHT;
    // the foot of the setback `d`; none on a face that bends away is past half its circle
    let foot = |f: &Support, d: f64| {
        let across = || bends_away(f).then(|| core::f64::consts::PI / f.kappa.abs());
        Some(f.point(f.arc_at(d).or_else(across)?))
    };
    match asked {
        Asked::Distances([da, db]) => {
            let cuts = |f: &Support, d: f64, other: Option<Vec2>| {
                bends_away(f) && other.is_some_and(|p| f.cuts(p, d))
            };
            if cuts(a, da, foot(b, db)) {
                Some(0)
            } else {
                cuts(b, db, foot(a, da)).then_some(1)
            }
        }
        Asked::DistanceAngle { distance, angle } => {
            let Some(fa) = a.arc_at(distance) else {
                // no foot on the first face, so no line that the other one could be in the way of
                return bends_away(a).then_some(0);
            };
            if ray_meets(b, a.point(fa), a.leaving(fa, angle)).is_some() {
                None
            } else if bends_away(b) {
                Some(1)
            } else {
                bends_away(a).then_some(0)
            }
        }
    }
}

/// The arc length along the support `on` (0 or 1, the size's first along 0) to the foot of a
/// chamfer of the offsets `r` (the size's first first), the pin's
/// `chamfer_section::foot_of_offsets` (#31445): its point `p` stands off each face's curve by
/// its offset, `kappa |p|^2 - 2 p . m = kappa r^2 - 2 r` (a straight face's `p . m = r`), so
/// both `p . m` are linear in `|p|^2`. `None` where no point stands off both, or its foot
/// falls behind the edge.
fn foot_of_offsets(wedge: f64, kappa: [f64; 2], r: [f64; 2], on: usize) -> Option<f64> {
    let [a, b] = &supports(wedge, kappa);
    let across = a.m.cross(b.m);
    // the point whose `p . m` are `x` and `y`
    let at = |x: f64, y: f64| {
        Vec2::new(
            (x * b.m.y - y * a.m.y) / across,
            (y * a.m.x - x * b.m.x) / across,
        )
    };
    let held = |f: &Support, r: f64| r - 0.5 * f.kappa * r * r;
    let fixed = at(held(a, r[0]), held(b, r[1]));
    let slope = at(0.5 * a.kappa, 0.5 * b.kappa);
    // |fixed + slope u|^2 = u, the root that is |fixed|^2 on straight faces
    let half = 0.5 - fixed.dot(slope);
    let root = (half * half - fixed.dot(fixed) * slope.dot(slope)).sqrt();
    let u = fixed.dot(fixed) / (half + root);
    let p = fixed + slope * u;
    if !u.is_finite() {
        return None;
    }
    if on == 0 { a } else { b }.arc_of(p)
}

/// Where the line of a chamfer asked `asked` lands on the face that is in the way of it
/// ([`blocked_by`]): that support (0 or 1, the size's first along 0) and the point in the
/// section's frame (`x` along its tangent at the edge, `y` towards the other face) the arc
/// length to the foot of the straight section's offsets `straight` (the size's first first)
/// round its curve. `None` where nothing is in the way, or no point stands off both faces at
/// those offsets: the size is read on the straight section. The pin's landing test in
/// `prepare_sized_offsets` (#31445), before its `face_reaches` asks whether the face holds
/// that point.
fn landing(wedge: f64, kappa: [f64; 2], asked: Asked, straight: [f64; 2]) -> Option<(usize, Vec2)> {
    let on = blocked_by(wedge, kappa, asked)?;
    let along = foot_of_offsets(wedge, kappa, straight, on)?;
    let k = *kappa.get(on)?;
    let f = Support {
        t: Vec2::new(1.0, 0.0),
        m: Vec2::new(0.0, 1.0),
        kappa: k,
    };
    Some((on, f.point(along)))
}

// ---------------------------------------------------------------- a chain's links

/// A link's chamfer measured on its faces' curves ([`on_chain`]), in its reading's face
/// order: the offsets, the straight distances from the edge to the feet, and the feet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Curved {
    pub(crate) offsets: [f64; 2],
    pub(crate) setbacks: [f64; 2],
    pub(crate) feet: [Point3; 2],
    /// The offsets with the first size's face first: the frame links compare in.
    along_first: [f64; 2],
}

/// How far a link's own wedge may be from its chain's for its chamfer to be measured on its
/// faces' curves (the pin's `(own - wedge).abs() <= 1e-5` in `prepare_chamfers_along`).
const OWN_WEDGE: f64 = 1e-5;

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// A link's chamfer on its faces' curves ([`measured`]): [`Measure::Straight`] where it is
/// read on the straight section before its section is looked at (no chamfer size, a side
/// that rolls over, a chain whose wedges differ or vary).
#[allow(clippy::too_many_arguments)] // the link, its chain, and the size
fn link(
    body: &Brep,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    rims: &Rims<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Measure, TraceError> {
    let straight = Measure::Straight { bent: false };
    let (Ok(r), Some(wedge)) = (&m.reading, m.wedge) else {
        return Ok(straight);
    };
    // a side that rolls over is supported by another face than the reading's
    if m.conflicting || m.varies || r.faces.iter().any(|f| rims.onto(e, *f).is_some()) {
        return Ok(straight);
    }
    let taken = measured(
        body,
        e,
        r,
        wedge,
        size,
        |f| rims.on_section(f).map(StandIn::surface),
        budget,
        stop,
    )?;
    // a distance and angle is held on an exact section alone (row BL30): a net's is its
    // stand-in's only where the two are one (row `PF9050`)
    if matches!(size, Size::Chamfer(Chamfer::DistanceAngle { .. }))
        && let Some(c) = taken.curved()
        && !all_run_as(body, e, r, |f| rims.on_section(f), &c, tol, budget, stop)?
    {
        return Ok(Measure::Straight { bent: true });
    }
    Ok(taken)
}

/// How a link's chamfer is measured ([`measured`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Measure {
    /// On the straight section, its section not taken exact; `bent`: its faces bend there (a
    /// section the faces do not hold exactly, or a link measured at another wedge than its
    /// own: row `BL30`'s distance and angle).
    Straight { bent: bool },
    /// Its faces bend and its section is exact: `curved`, its chamfer on the faces' curves;
    /// `None` where the exact section has no chamfer of the sizes asked and no face is in the
    /// way ([`blocked_by`]), or the straight section's chamfer lands past the end of the face
    /// in the way (row `PF4822`): it is read on the straight section (the pin's fallback in
    /// `prepare_sized_offsets`, row `PF3040`, docs/12 `chamfer-section-straight-fallback`),
    /// and `exact` says what it is built at ([`Exact::note`]).
    Exact {
        exact: Exact,
        curved: Option<Curved>,
    },
    /// Its section is exact and has no chamfer of the sizes asked: `face` is in the way of it
    /// ([`blocked_by`]) and the straight section's chamfer lands on that face. Refused
    /// [`SizeError::ChamferThroughFace`].
    Through { exact: Exact, face: FaceId },
}

impl Measure {
    /// Its chamfer on the faces' curves, where it has one.
    pub(crate) const fn curved(&self) -> Option<Curved> {
        match self {
            Self::Exact { curved, .. } => *curved,
            Self::Straight { .. } | Self::Through { .. } => None,
        }
    }

    /// Whether the offsets of its feet on the faces' curves belong to feet nearer the edge too
    /// (row `PF9405`, [`twin_nearer`]): a solve from them alone may build those instead.
    pub(crate) fn twinned(&self) -> bool {
        self.curved().is_some() && self.exact().is_some_and(Exact::twinned)
    }

    /// Where its feet stand on the faces' curves at the sizes asked, from the edge's point and in
    /// the reading's face order: on an exact section alone, whether or not a pair of offsets states
    /// them (row `PF11621`). `None` where a distance runs past half its face's circle, an angle's
    /// line misses the other face, or a face is in the way of the line between them.
    pub(crate) fn feet_as_asked(&self, faces: [FaceId; 2]) -> Option<[Vec3; 2]> {
        let exact = self.exact().filter(|x| x.in_the_way().is_none())?;
        let [a, b] = supports(exact.wedge, exact.kappa);
        let fa = a.arc_at(exact.asked.first())?;
        let fb = match exact.asked {
            Asked::Distances([_, d]) => b.arc_at(d)?,
            Asked::DistanceAngle { angle, .. } => ray_meets(&b, a.point(fa), a.leaving(fa, angle))?,
        };
        let (_, [x, y]) = exact.at;
        let to3 = |f: Vec2| x * f.x + y * f.y;
        let [fa, fb] = [to3(a.point(fa)), to3(b.point(fb))];
        Some(if faces[0] == exact.along {
            [fa, fb]
        } else {
            [fb, fa]
        })
    }

    /// Its section, where that is exact.
    const fn exact(&self) -> Option<&Exact> {
        match self {
            Self::Exact { exact, .. } | Self::Through { exact, .. } => Some(exact),
            Self::Straight { .. } => None,
        }
    }

    /// The face its chamfer would run through, where it is refused for that: the one it has no
    /// chamfer for, or the one in the way of its flat (`section`) on the faces' curves
    /// ([`in_the_way`]).
    pub(crate) fn through(&self, section: Profile) -> Option<FaceId> {
        match self {
            Self::Through { face, .. } => Some(*face),
            Self::Exact {
                exact,
                curved: Some(_),
            } if matches!(section, Profile::Chord) => exact.in_the_way(),
            Self::Exact { .. } | Self::Straight { .. } => None,
        }
    }
}

/// A link's sizes on its exact section ([`Measure::Exact`]): what is asked, and what the
/// section is, in the first size's frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Exact {
    edge: EdgeId,
    /// The face the first size is along, and the other.
    along: FaceId,
    across: FaceId,
    /// The edge's point it is read at, and the section's frame there ([`Section::Fits`]).
    at: (Point3, [Vec3; 2]),
    /// Whether the chamfer cuts the solid between the faces, not fills the void there.
    cut: bool,
    wedge: f64,
    /// The faces' bends, the first size's face first.
    kappa: [f64; 2],
    asked: Asked,
}

impl Exact {
    /// Whether the offsets of the sizes asked also belong to feet nearer the edge
    /// ([`twin_nearer`]).
    fn twinned(&self) -> bool {
        let Section::Fits {
            offsets: [ra, _], ..
        } = offsets(self.wedge, self.kappa, self.asked)
        else {
            return false;
        };
        let [a, b] = supports(self.wedge, self.kappa);
        // the first size is the distance to its foot, whatever the second is
        twin_nearer(&a, &b, self.asked.first(), ra)
    }

    /// Whether the size asked is two distances.
    pub(crate) const fn of_distances(&self) -> bool {
        matches!(self.asked, Asked::Distances(_))
    }

    /// The face the chamfer on the faces' curves may not run through ([`in_the_way`]).
    fn in_the_way(&self) -> Option<FaceId> {
        let on = in_the_way(&supports(self.wedge, self.kappa), self.asked, self.cut)?;
        Some(if on == 0 { self.along } else { self.across })
    }

    /// The first distance of the largest share of the refused size (an angle, and the two
    /// distances' proportion, kept) that has a chamfer here, runs through no face and stands both
    /// its feet on their faces, by halving; `None` where none down to a millionth does. A refused
    /// size's feet leave its faces once as it grows from the edge.
    ///
    /// perf: on the refusal alone, two point-on-face queries a step, 50 steps.
    ///
    /// # Errors
    ///
    /// [`on_face`]'s.
    fn largest_share(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Length>, TraceError> {
        let (p, [x, y]) = self.at;
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            let asked = self.asked.scaled(mid);
            let mut holds = Self { asked, ..*self }.in_the_way().is_none();
            if let (true, Section::Fits { feet, .. }) =
                (holds, offsets(self.wedge, self.kappa, asked))
            {
                for (face, f) in [self.along, self.across].into_iter().zip(feet) {
                    let q = p + x * f.x + y * f.y;
                    holds = holds && on_face(body, self.edge, face, q, budget, stop)?;
                }
            } else {
                holds = false;
            }
            if holds { lo = mid } else { hi = mid }
        }
        Ok((lo > 1e-6).then(|| Length::from_mm(lo * self.asked.first())))
    }

    /// This section asked an equal chamfer of `d`, on its faces' curves, where it has one.
    fn at_size(&self, d: f64) -> Option<(Self, Section)> {
        let asked = Asked::Distances([d, d]);
        match offsets(self.wedge, self.kappa, asked) {
            Section::NoChamfer(_) => None,
            fits @ Section::Fits { .. } => Some((Self { asked, ..*self }, fits)),
        }
    }

    /// The sizes a chamfer read on the straight section is built at, measured as the ones
    /// asked are on the faces' curves, the first along support 1 (in [`Asked`]'s form); `None`
    /// where the straight section holds no chamfer either. The straight section's offsets
    /// `r_1`, `r_2` ([`offsets`] on straight supports) are held off the faces' own circles:
    /// their point is where the two offset circles meet nearest the straight section's point,
    /// and its feet are its nearest points on the circles (as the chamfer is built, row
    /// `PF1289`'s offsets).
    fn built(&self) -> Option<Asked> {
        let Section::Fits {
            offsets: r,
            feet: [flat, _],
            ..
        } = offsets(self.wedge, [0.0, 0.0], self.asked)
        else {
            return None;
        };
        let [a, b] = supports(self.wedge, self.kappa);
        // the straight section's point stands `r_1` off support 1's tangent at its foot
        let near = flat + a.m * r[0];
        let p = offsets_meet([(&a, r[0]), (&b, r[1])], near)?;
        let (sa, sb) = (a.arc_of(p)?, b.arc_of(p)?);
        let (fa, fb) = (a.point(sa), b.point(sb));
        Some(match self.asked {
            // measured along the faces from the edge, as asked (ruling D59)
            Asked::Distances(_) => Asked::Distances([sa, sb]),
            Asked::DistanceAngle { .. } => {
                let along = fb - fa;
                // the angle `leaving` turns from the tangent back towards the edge
                let angle = fmath::atan2(along.dot(a.inward(sa)), -along.dot(a.tangent(sa)));
                Asked::DistanceAngle {
                    distance: sa,
                    angle,
                }
            }
        })
    }

    /// Whether a distance and angle has no line here at all: from its distance's foot at its angle
    /// it misses the other face (or the distance runs past half the first face's circle). Not a
    /// line whose offsets alone fold: that one is held at every station (row `PF9077`).
    fn misses(&self) -> bool {
        let Asked::DistanceAngle { distance, angle } = self.asked else {
            return false;
        };
        let [a, b] = supports(self.wedge, self.kappa);
        a.arc_at(distance)
            .and_then(|fa| ray_meets(&b, a.point(fa), a.leaving(fa, angle)))
            .is_none()
    }

    /// The warning on a link read on the straight section: its pick is chamfered at other
    /// sizes than asked (row `PF4823`), measured as they are asked on the faces' curves;
    /// `None` where those sizes differ from the asked ones by no more than `tol` (an angle by
    /// its turn at the asked distance), or the straight section holds no chamfer either.
    pub(crate) fn note(&self, tol: f64) -> Option<scx_brep::op::Warning> {
        use scx_brep::op::{ChamferSize, Mm, NotHonoured, Rad, Warning, WarningKind};
        let built = self.built()?;
        let size = |x: Asked| match x {
            Asked::Distances([first, second]) => ChamferSize::Distances {
                first: Mm::new(first),
                second: Mm::new(second),
            },
            Asked::DistanceAngle { distance, angle } => ChamferSize::DistanceAngle {
                distance: Mm::new(distance),
                angle: Rad::new(angle),
            },
        };
        let apart = match (self.asked, built) {
            (Asked::Distances([a0, a1]), Asked::Distances([b0, b1])) => {
                (a0 - b0).abs().max((a1 - b1).abs())
            }
            (
                Asked::DistanceAngle {
                    distance: d,
                    angle: a,
                },
                Asked::DistanceAngle {
                    distance: e,
                    angle: b,
                },
            ) => (d - e).abs().max((a - b).abs() * d),
            _ => f64::INFINITY,
        };
        (apart > tol).then(|| Warning {
            entity: scx_brep::Entity::Edge(self.edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ChamferOnStraightSection {
                    along: self.along,
                    asked: size(self.asked),
                    built: size(built),
                },
            },
        })
    }
}

/// The point `r_1` off support 1 and `r_2` off support 2 nearest `near`, each offset towards
/// its face's centre of curvature (or along `m` on a straight face). A point `r` off a support
/// of bend `k` satisfies `P.m - r - k (|P|^2 - r^2) / 2 = 0` (its circle about `m / k`, radius
/// `1/k - r`, multiplied out by `k / 2`, so it stays well conditioned as `k` goes to 0, where
/// it is the line `P.m = r`). Two such equations less each other's `|P|^2` term leave a line
/// through both points; the root nearest `near` on it is the one taken.
fn offsets_meet(at: [(&Support, f64); 2], near: Vec2) -> Option<Vec2> {
    // each as `alpha |P|^2 + beta . P + gamma = 0`
    let [c0, c1] = at.map(|(f, r)| (-0.5 * f.kappa, f.m, 0.5 * f.kappa * r * r - r));
    let ((a0, b0, g0), (a1, b1, g1)) = (c0, c1);
    // the line `n . P = c` through both points: `a1 * eq0 - a0 * eq1`, or both lines
    let finite = |p: Vec2| (p.x.is_finite() && p.y.is_finite()).then_some(p);
    let (n, c, conic) = if a0.abs().max(a1.abs()) < 0.5 * STRAIGHT {
        // two straight faces: `b0 . P = -g0`, `b1 . P = -g1`
        let det = b0.cross(b1);
        return finite(Vec2::new(-g0 * b1.y + g1 * b0.y, -b0.x * g1 + b1.x * g0) / det);
    } else if a0.abs() >= a1.abs() {
        (b1 * a0 - b0 * a1, g0 * a1 - g1 * a0, c0)
    } else {
        (b1 * a0 - b0 * a1, g0 * a1 - g1 * a0, c1)
    };
    let len = n.length();
    if !(len > 0.0 && len.is_finite()) {
        return None;
    }
    let (n, c) = (n / len, c / len);
    // the line's point nearest `near`, and its direction
    let p0 = near + n * (c - n.dot(near));
    let d = Vec2::new(-n.y, n.x);
    let (alpha, beta, gamma) = conic;
    // alpha t^2 + bq t + cq = 0 along `p0 + t d`
    let bq = 2.0 * alpha * p0.dot(d) + beta.dot(d);
    let cq = alpha * p0.dot(p0) + beta.dot(p0) + gamma;
    let disc = bq * bq - 4.0 * alpha * cq;
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    // the root nearer 0, without cancellation as `alpha` goes to 0
    let q = -0.5 * (bq + bq.signum() * disc.sqrt());
    finite(p0 + d * (cq / q))
}

/// The chamfer `size` of edge `e` read at `r`, measured at its chain's wedge `wedge`, on its
/// faces' curves where its section is exact (module docs, [`Measure`]), each face's surface or
/// the analytic one `stand_in` names for it.
///
/// # Errors
///
/// As [`on_chain`], for one edge.
pub(crate) fn measured<'s>(
    body: &'s Brep,
    e: EdgeId,
    r: &Reading,
    wedge: f64,
    size: &Size,
    stand_in: impl Fn(FaceId) -> Option<&'s Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Measure, TraceError> {
    let refuse = |cause| TraceError::Size { edge: e, cause };
    let straight = Measure::Straight { bent: false };
    let Size::Chamfer(chamfer) = *size else {
        return Ok(straight);
    };
    // a chamfer held by its offsets is not measured from the edge
    if matches!(chamfer, Chamfer::Offsets { .. }) {
        return Ok(straight);
    }
    let Reading {
        p,
        faces,
        uv: _,
        n: _,
        into,
    } = *r;
    let [b0, b1] = into;
    let Some(([m0, m1], mut bends)) = bends_at(body, e, r)? else {
        return Ok(straight);
    };
    let mut surfaces = Vec::with_capacity(2);
    for face in faces {
        let s = body
            .face(face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        surfaces.push(stand_in(face).unwrap_or(s));
    }
    let bent = bends.iter().any(|x| x.abs() > STRAIGHT);
    // a net that stands for a plane is straight in the section: what it bends by at the edge's
    // point is its rounding or a ripple within the plane's proof, no circle it runs on along
    for (k, s) in bends.iter_mut().zip(&surfaces) {
        if matches!(s, Surface::Plane(_)) {
            *k = 0.0;
        }
    }
    let own = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let exact = match surfaces.as_slice() {
        [s0, s1] => scx_surface::blend::sections_exact([s0, s1], [p, p]),
        _ => false,
    };
    let bends_on = bends.iter().any(|x| x.abs() > STRAIGHT);
    if !(bends_on && exact && (own - wedge).abs() <= OWN_WEDGE) {
        return Ok(Measure::Straight { bent });
    }
    // from here the section is exact: a size it has no chamfer for is read on the straight
    // section (below), never refused as not held
    let positive = |l: Length| {
        let x = l.mm();
        if x.is_finite() && x > 0.0 {
            Ok(x)
        } else {
            Err(refuse(SizeError::NotPositive { size: l }))
        }
    };
    // the size along its first face, and which of the reading's faces that is
    let along_index = |along| match faces {
        [f, _] if f == along => Ok(0),
        [_, f] if f == along => Ok(1),
        _ => Err(refuse(SizeError::NotAlong {
            edge: e,
            face: along,
        })),
    };
    let (asked, first) = match chamfer {
        Chamfer::Equal(d) => {
            let d = positive(d)?;
            (Asked::Distances([d, d]), 0)
        }
        Chamfer::Distances {
            first,
            second,
            along,
        } => (
            Asked::Distances([positive(first)?, positive(second)?]),
            along_index(along)?,
        ),
        Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        } => {
            crate::size::angle_in_range(angle).map_err(refuse)?;
            (
                Asked::DistanceAngle {
                    distance: positive(distance)?,
                    angle,
                },
                along_index(along)?,
            )
        }
        Chamfer::Offsets { .. } => return Ok(straight),
    };
    let other = 1 - first;
    // the faces' wedge lies on the side of face 0 that face 1 leaves it to
    let between = if b1.dot(r.n[0]) > 0.0 {
        Side::Front
    } else {
        Side::Back
    };
    let cut = solid_on(body, faces[0], between);
    let at = |xs: [f64; 2], i: usize| xs.get(i).copied().unwrap_or(0.0);
    // the section's frame: `x` into the first size's face, `y` towards the other
    let (x, y) = if first == 0 { (b0, m0) } else { (b1, m1) };
    let kappa = [at(bends, first), at(bends, other)];
    let [f0, f1] = faces;
    let exact = Exact {
        edge: e,
        along: if first == 0 { f0 } else { f1 },
        across: if first == 0 { f1 } else { f0 },
        at: (p, [x, y]),
        cut,
        wedge,
        kappa,
        asked,
    };
    match offsets(wedge, kappa, asked) {
        Section::Fits {
            offsets: along_first,
            setbacks,
            feet,
        } => {
            let to3 = |f: Vec2| p + x * f.x + y * f.y;
            let swap = |v: [f64; 2]| swap_first(v, first);
            let [fa, fb] = feet;
            let feet = if first == 0 {
                [to3(fa), to3(fb)]
            } else {
                [to3(fb), to3(fa)]
            };
            Ok(Measure::Exact {
                exact,
                curved: Some(Curved {
                    offsets: swap(along_first),
                    setbacks: swap(setbacks),
                    feet,
                    along_first,
                }),
            })
        }
        // No chamfer of the sizes asked on the exact section (the angle's line misses the
        // other face, the distances fold on the faces' curves, the offsets' setbacks on the
        // straight section fold at this wedge): the size is read on the straight section, as
        // the pin's `prepare_sized_offsets` reads it (row PF3040; its chamfer's sizes are not
        // the ones asked, docs/12 `chamfer-section-straight-fallback`, carried). Where a face
        // that bends away is in the way of the line asked ([`blocked_by`], #31445) and the
        // straight section's foot lands on that face all the same (the pin's `face_reaches`),
        // it is refused as larger than that face (the pin's `larger_than_face`, row PF4822,
        // [`Measure::Through`]);
        // past the face's end the straight section is built, and named where its sizes are not
        // the ones asked ([`Exact::note`], row PF4823).
        Section::NoChamfer(_) => {
            let straight_read = Measure::Exact {
                exact,
                curved: None,
            };
            let straight = size
                .at_wedge(e, faces, wedge, Profile::Chord)
                .ok()
                .map(|a| swap_first(a.offsets, first));
            let Some((on, f)) = straight.and_then(|r| landing(wedge, kappa, asked, r)) else {
                return Ok(straight_read);
            };
            // the face the size's support `on` is, and its frame in the section
            let i = if on == 0 { first } else { other };
            let (Some(&face), Some(&into), Some(&towards)) =
                (faces.get(i), into.get(i), [m0, m1].get(i))
            else {
                return Ok(straight_read);
            };
            let point = p + into * f.x + towards * f.y;
            if on_face(body, e, face, point, budget, stop)? {
                return Ok(Measure::Through { exact, face });
            }
            Ok(straight_read)
        }
    }
}

/// Whether `point`, a foot of edge `e`'s chamfer, is on `face`.
///
/// # Errors
///
/// The budget's and the stop's; [`TraceError::NoFoot`] where the face does not read.
fn on_face(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    point: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    scx_bodyq::face_contains(body, face, point, budget, stop).map_err(|cause| match cause {
        scx_bodyq::BodyqError::Cancelled => TraceError::Stopped,
        scx_bodyq::BodyqError::Exhausted { limit } => {
            TraceError::Exhausted(scx_num::budget::Exhausted { limit })
        }
        _ => TraceError::NoFoot { edge: e, face },
    })
}

/// The cosine between the faces' normals at the feet of the setbacks `distances` along the
/// faces of the reading `r` of edge `e` (in its face order), each foot its distance of arc from
/// the edge (ruling D59), on the faces' own curves in the section square to the edge; `None`
/// where the setbacks fold there ([`Section::NoChamfer`]). A conic tangent to both faces at
/// those feet has its middle weight from it ([`crate::two_distance_conic`], row `PF6515`).
///
/// # Errors
///
/// As [`bends_at`].
pub(crate) fn normals_at_feet(
    body: &Brep,
    e: EdgeId,
    r: &Reading,
    distances: [f64; 2],
) -> Result<Option<f64>, TraceError> {
    let Some((_, bends)) = bends_at(body, e, r)? else {
        return Ok(None);
    };
    let [b0, b1] = r.into;
    let wedge = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let Section::Fits { .. } = offsets(wedge, bends, Asked::Distances(distances)) else {
        return Ok(None);
    };
    let [a, b] = supports(wedge, bends);
    let [da, db] = distances;
    Ok(Some(a.inward(da).dot(b.inward(db)).clamp(-1.0, 1.0)))
}

/// Each face's tangent towards the other face and how far it bends towards it ([`bends_at`]).
type Bends = ([Vec3; 2], [f64; 2]);

/// Each face's unit direction in the plane square to the edge at the reading `r`, square to
/// its own tangent towards the other face, and how far the face bends towards it there
/// (1/length, in the reading's face order); `None` where the faces' tangents are parallel.
///
/// # Errors
///
/// [`TraceError::NotTwoFaces`] where a face is missing, [`TraceError::NoFoot`] where its
/// curvature does not read.
pub(crate) fn bends_at(body: &Brep, e: EdgeId, r: &Reading) -> Result<Option<Bends>, TraceError> {
    let [b0, b1] = r.into;
    let towards = [unit(b1 - b0 * b0.dot(b1)), unit(b0 - b1 * b1.dot(b0))];
    let [Some(m0), Some(m1)] = towards else {
        return Ok(None);
    };
    let mut bends = [0.0; 2];
    for (((slot, face), (uv, b)), towards) in bends
        .iter_mut()
        .zip(r.faces)
        .zip(r.uv.into_iter().zip(r.into))
        .zip([m0, m1])
    {
        let s = body
            .face(face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        let k = curvature_vector(s, uv, b).ok_or(TraceError::NoFoot { edge: e, face })?;
        *slot = k.dot(towards);
    }
    Ok(Some(([m0, m1], bends)))
}

/// Whether a chamfer held at every station on edge `e` is held from the edge (rows `PF4992`,
/// `PF5145`, [`scx_surface::blend::Size::Chords`]) rather than by the pin's station-wise law
/// ([`scx_surface::blend::Size::Setbacks`], #30528), chosen up front from the kinds of the
/// link's faces and edge: by the setbacks only where both faces are proved straight in the
/// plane square to the edge all along it ([`straight_along`]), from the edge everywhere else.
///
/// The pin's law measures the setbacks in the tangent planes at its feet, back from where those
/// planes meet. Where both faces are straight in the section that is the edge, and the two laws
/// are one chamfer, so the pin's is kept (perf: with its closed forms). Where a face bends the
/// planes meet away from the edge and the pin's feet land off the distance asked, more the
/// further the setback reaches round the bend (8 asked, 4.87 and 5.45 built on a hole through a
/// round of radius 10; -6.4%..+12% of a 5 on a hell rim): docs/12
/// `chamfer-held-at-feet-short-on-a-round`. There the chamfer is held from the edge at every
/// distance, each foot the distance asked from it, as row `PF2094` measures a link whose
/// section is exact (Brett's ruling D50 option b, 12-17).
///
/// No station is read. A face may be straight in the section at some stations of a link and
/// bend at the others: a rod cut by a leaning plane is straight at its rim's top and bottom
/// and bends most at its sides (row `PF6269`), the toilet's round is straight at the rim's
/// joint with the top's arcs (row `PF6215`). Straight readings at any number of stations do
/// not say that the face is straight between them, and a station that does not read, or a
/// budget spent on one, would pass for a straight one (t2 1221zzSH, 1221zzTB). A link not
/// proved straight is held from the edge, which holds the same feet where it is straight after
/// all.
pub(crate) fn held_from_edge(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return true;
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return true;
    };
    let faces: Vec<&Surface> = edge
        .fins()
        .filter_map(|f| body.face(f.face))
        .map(scx_brep::Face::surface)
        .collect();
    match faces[..] {
        [a, b] => !straight_along([a, b], curve),
        _ => true,
    }
}

/// Whether both of an edge's `faces` are proved straight in the plane square to the edge at
/// every point of it, from their kinds and the edge's `curve`:
///
/// - a plane is straight in every section;
/// - a cylinder, a cone or an extrusion is where the other face is a plane square to its
///   axis (the direction it is extruded along): the edge runs in that plane, so the plane
///   square to the edge holds the axis' direction, and meets the face in its ruling;
/// - a cylinder or a cone is where the edge is a circle square to its axis, a parallel of it.
///   The circle's plane is read, not its kind alone: a tolerant edge may hold a circle a
///   little tilted for the ellipse the faces meet in.
///
/// Square is exact on the stored directions ([`cross_is_zero`]), with no angle allowed: a
/// plane any angle off square cuts an ellipse, whose sections bend (t2 1221zzUI). `false`
/// where neither shows it, a NURBS face among them: such a link is held from the edge, which
/// holds the same feet where it is straight after all.
fn straight_along(faces: [&Surface; 2], curve: &Curve) -> bool {
    // whether two stored directions are parallel, either way round
    let parallel = |a: Vec3, b: Vec3| {
        let some = |v: Vec3| v.length() > 0.0 && v.length().is_finite();
        some(a) && some(b) && cross_is_zero(Point3::ORIGIN, Point3::ORIGIN + a, b)
    };
    let square_to = |other: &Surface, along: Vec3| matches!(other, Surface::Plane(p) if parallel(p.frame().z().into(), along));
    let parallel_of =
        |axis: Vec3| matches!(curve, Curve::Circle(c) if parallel(c.frame().z().into(), axis));
    let ruled = |other: &Surface, axis: Vec3| parallel_of(axis) || square_to(other, axis);
    let [a, b] = faces;
    [(a, b), (b, a)]
        .into_iter()
        .all(|(face, other)| match face {
            Surface::Plane(_) => true,
            Surface::Cylinder(c) => ruled(other, c.frame().z().into()),
            Surface::Cone(c) => ruled(other, c.frame().z().into()),
            Surface::Procedural(p) => match p.definition() {
                Definition::Extrusion(x) => square_to(other, x.along()),
                _ => false,
            },
            _ => false,
        })
}

/// Row `PF1992` (D70 = B, t2 1218zz90): whether a chamfer of distances on edge `e` between
/// `faces` keeps constant offsets at its own wedge, a performance shortcut giving the same
/// feet as holding it at every station ([`Size::held_law`]). Proved from the faces' exact
/// classes only: both sections square to the edge are straight lines meeting at the spine at
/// one wedge over the whole edge. Two planes on their line; or an edge on a circle whose two
/// faces are each a plane square to its axis or a coaxial cylinder or cone (straight
/// meridians), an axis or a plane that leans or stands off moving neither foot, `reach` mm out at
/// most, by more than a line is read within ([`turned_about`]). Not a sphere or torus (curved meridians), and
/// not a cylinder or cone along a generator: its section square to the edge is a circle or a
/// conic, along which the asked distance is measured.
pub(crate) fn sections_straight(body: &Brep, e: EdgeId, faces: [FaceId; 2], reach: f64) -> bool {
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let (Some(a), Some(b)) = (surface(faces[0]), surface(faces[1])) else {
        return false;
    };
    if matches!((a, b), (Surface::Plane(_), Surface::Plane(_))) {
        return true;
    }
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return false;
    };
    let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let tol = crate::split_support::fine(body);
    let within = c.radius().mm() + reach;
    [a, b].iter().all(|s| turned_about(s, o, z, within, tol))
}

/// Whether surface `s` is a plane square to the axis `(o, a)` or a cylinder or cone about it, no
/// point of it within `within` mm of `o` standing off the one that is exactly so by more than
/// `tol`. A lean of the axis is charged over that length, and the axis's own distance is read
/// beside `o`: far along a leaning axis its frame's origin may lie on `a` where the wall beside
/// the edge does not (row `PF1992`, review 1245B; a fixed angle bounds neither).
fn turned_about(s: &Surface, o: Point3, a: Vec3, within: f64, tol: f64) -> bool {
    let lean = |z: Vec3| z.cross(a).length() * within;
    let on_axis = |f: &scx_num::frame::Frame| {
        let z = Vec3::from(f.z());
        let d = o - f.origin();
        (d - z * d.dot(z)).length() + lean(z) <= tol
    };
    match s {
        Surface::Plane(p) => lean(p.frame().z().into()) <= tol,
        Surface::Cylinder(c) => on_axis(c.frame()),
        Surface::Cone(c) => on_axis(c.frame()),
        _ => false,
    }
}

/// What [`held_constant`] reads for a chamfer held from the edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Constant {
    /// The same offsets all along the edge.
    Offsets(Curved),
    /// A distance and angle whose line misses the other face on the edge's one section
    /// ([`Exact::misses`]): read on the straight section, as before it was held (the pin's
    /// fallback, row `PF3040`), under [`Exact::note`]'s warning, which [`on_chain`] gives.
    Straight,
    /// No constant offsets: it is held station by station.
    None,
}

/// Row `PF1992`: the constant offsets that hold the distances of a chamfer `size` at every
/// station of an edge whose faces' sections square to it are exactly lines or circles, the same
/// all along it ([`scx_surface::blend::sections_exact`]: a cylinder cut along its generator, a
/// sphere or torus beside a coaxial face), at the link's own wedge ([`measured`]); [`Constant::None`]
/// for other faces, where the section has no chamfer of those distances and no face is in its
/// way, and where those offsets belong to feet nearer the edge too ([`twin_nearer`]), which are
/// held station by station. The feet are the asked distances along the faces'
/// sections, the law of [`scx_surface::blend::Size::Chords`] ([`Size::held_law`]), read once:
/// the blend is then the closed form the held sections are fitted to. `stand_in` gives the
/// analytic surface a face stands for, where the plan read one; it is taken only where the
/// distances along the face itself are proved to be those along it ([`all_run_as`], row `PF9050`),
/// and the face is held station by station elsewhere.
///
/// # Errors
///
/// As [`measured`]: [`SizeError::ChamferThroughFace`] for distances whose chord runs through a face,
/// [`SizeError::ConicFolds`] for a conic's angle whose line misses the other face.
#[allow(clippy::too_many_arguments)] // the link, its size, and what holds it
pub(crate) fn held_constant<'s>(
    body: &'s Brep,
    e: EdgeId,
    r: &Reading,
    (size, section): (&Size, Profile),
    stand_in: impl Fn(FaceId) -> Option<&'s StandIn>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Constant, TraceError> {
    let [b0, b1] = r.into;
    let wedge = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let m = measured(
        body,
        e,
        r,
        wedge,
        size,
        |f| stand_in(f).map(StandIn::surface),
        budget,
        stop,
    )?;
    let conic = matches!(section, Profile::Conic(_));
    // a conic is not its feet's chord: a face in the chord's way is not in its
    let Some(face) = m.through(section).filter(|_| !conic) else {
        let Some(c) = m.curved() else {
            return match m.exact() {
                Some(x) if x.misses() && conic => Err(TraceError::Size {
                    edge: e,
                    cause: SizeError::ConicFolds { edge: e },
                }),
                Some(x) if x.misses() => Ok(Constant::Straight),
                _ => Ok(Constant::None),
            };
        };
        // offsets that belong to nearer feet too do not hold the distances asked, and a conic's
        // centre on a face gives that foot no normal
        let held = !m.twinned()
            && (!conic || scx_surface::blend::conic_offsets_hold(c.offsets))
            && all_run_as(body, e, r, stand_in, &c, tol, budget, stop)?;
        return Ok(if held {
            Constant::Offsets(c)
        } else {
            Constant::None
        });
    };
    let fits = match m.exact() {
        Some(x) if x.cut && matches!(size, Size::Chamfer(Chamfer::Equal(_))) => {
            largest(body, core::slice::from_ref(x), 0.0, budget, stop)?
        }
        Some(x) => x.largest_share(body, budget, stop)?,
        None => None,
    };
    Err(TraceError::Size {
        edge: e,
        cause: SizeError::ChamferThroughFace {
            edge: e,
            face,
            fits,
        },
    })
}

/// A face of a chamfer's reading beside the quadric it stands for, or is ([`all_run_as`]).
struct Side1<'s> {
    claim: Option<&'s StandIn>,
    own: &'s Surface,
    quadric: &'s Surface,
    /// The edge's point on the face.
    hint: Point2,
    foot: Point3,
    /// The quadric's normal at the foot, and its curvature vector across the edge there.
    m: Vec3,
    bend: Vec3,
    /// How far the face's bend at the edge puts the foot off the quadric.
    off: f64,
}

/// What stopped a surface operation, where it is the budget or the stop.
const fn halted(cause: &SurfaceError) -> Option<TraceError> {
    match cause {
        SurfaceError::Exhausted(x) => Some(TraceError::Exhausted(*x)),
        SurfaceError::Stopped => Some(TraceError::Stopped),
        _ => None,
    }
}

/// The foot of `p` on `s`, the one near `hint` where one is given; `None` where it does not read.
///
/// # Errors
///
/// The budget's and the stop's.
fn foot_on(
    s: &Surface,
    p: Point3,
    hint: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot<Point2>>, TraceError> {
    match s.invert(p, hint, None, budget, stop) {
        Ok(x) => Ok(Some(*x.foot())),
        Err(x) => halted(&x).map_or(Ok(None), Err),
    }
}

/// Whether `curve` is proved within `most` of `s` all over `over` ([`curve_surface_gap`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn stays_by(
    curve: &Curve,
    over: &Extent1d,
    s: &Surface,
    most: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    match curve_surface_gap(curve, over, s, Aim::near(most), budget, stop) {
        Ok(b) => Ok(b.upper() <= most),
        Err(GapError::Undecided { reached, why }) => match why {
            Short::Exhausted(x) => Err(TraceError::Exhausted(x)),
            Short::Stopped => Err(TraceError::Stopped),
            _ => Ok(reached.upper() <= most),
        },
        Err(_) => Ok(false),
    }
}

/// The most a foot read on the quadrics two faces stand for may be proved off the distance asked
/// along the faces themselves, as a part of that distance; nor by more than half the trace's
/// tolerance, within which a chain's links agree on theirs ([`chain_takes_curved`]). A net's
/// normals are proved to the rounding of its points over the length of its spans, 1e-10 or so of
/// an angle where the spans are short: a tighter bound would be of the rounding, not of the net.
const HELD: f64 = 1e-7;

/// Whether each foot of `c`, read on the quadrics that `stand_in` names for the faces of the
/// reading `r`, is proved to stand its distance from edge `e` along the face itself, within
/// [`HELD`] of the distance and half of `tol`. Asked before anything is traced; a chamfer not
/// proved so is solved on the faces.
///
/// The claim the plan read holds within the body's tolerance, which bounds no distance along the
/// face: a net 1e-7 off a cylinder of radius 10 bent 0.09986 for 0.1 at the edge, and both feet
/// were 1e-4 off (row `PF9050`). So the net is proved again ([`StandIn::follows`]) over its face and
/// the foot, its place within `delta` of the quadric and its normals within `theta` of the
/// quadric's. The section's plane holds the quadric's normals ([`sections_exact`]), so:
///
/// - **Length.** The face's section leans from the quadric's circle (or line) by at most `theta`,
///   and so never turns back. Over the arc `phi` of radius `rho` its length is between
///   `(rho - delta) phi` and `(rho + delta) phi / cos theta`, however often it rises and falls: off
///   the arc's by at most `delta phi + d theta^2`.
/// - **Foot.** The blend's centre stands off the two faces by `c`'s offsets, read from the edge's
///   point, the faces' directions there and the net's bend. Each face moves it along its normal by
///   at most `delta`, by the edge's distance from the quadric, by `theta` times the setback and the
///   offset, and by half the setback squared times the error of the bend; the two together by the
///   sum over the sine of the angle between the normals at the feet. A foot moves with it, by the
///   ratio of the quadric's radius there to the centre's, and by `theta` times its offset.
///
/// Each of these is held to a `share` of what the foot may be off, over that sine and that ratio:
/// eight in all, and a factor of two over them for what is of second order. They are lengths read
/// in the section, so where the body stands does not enter; a net whose stored coordinates are
/// too coarse for them is not proved, and solved.
///
/// The edge is proved that close to both quadrics all along ([`stays_by`]), so to where they
/// cross but for the sine between them there, and the one reading holds at every station: the
/// sections are the same all along the edge. The bend is compared where the offsets were made from
/// it, at the reading's own point.
///
/// [`sections_exact`]: scx_surface::blend::sections_exact
///
/// # Errors
///
/// The budget's and the stop's; [`TraceError::NoFoot`] where a bend does not read.
#[allow(clippy::too_many_arguments)] // the link, its section, and what holds it
fn all_run_as<'s>(
    body: &'s Brep,
    e: EdgeId,
    r: &Reading,
    stand_in: impl Fn(FaceId) -> Option<&'s StandIn>,
    c: &Curved,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let claims = r.faces.map(&stand_in);
    if claims.iter().all(Option::is_none) {
        return Ok(true);
    }
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let mut sides = Vec::with_capacity(2);
    let [b0, b1] = r.into;
    let Some(along) = unit(b0.cross(b1)) else {
        return Ok(false);
    };
    for ((((face, claim), into), uv), (foot, d)) in r
        .faces
        .into_iter()
        .zip(claims)
        .zip(r.into)
        .zip(r.uv)
        .zip(c.feet.into_iter().zip(c.setbacks))
    {
        let own = body
            .face(face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        let quadric = claim.map_or(own, StandIn::surface);
        let (Some(near), Some(far)) = (
            foot_on(quadric, r.p, None, budget, stop)?,
            foot_on(quadric, foot, None, budget, stop)?,
        ) else {
            return Ok(false);
        };
        let Some(m) = quadric.normal(far.at, [scx_nurbs::Approach::Above; 2]) else {
            return Ok(false);
        };
        let m = Vec3::from(m);
        let Some(bend) = unit(m.cross(along)).and_then(|t| curvature_vector(quadric, far.at, t))
        else {
            return Ok(false);
        };
        let (Some(own_bend), Some(at_edge)) = (
            curvature_vector(own, uv, into),
            curvature_vector(quadric, near.at, into),
        ) else {
            return Ok(false);
        };
        sides.push(Side1 {
            claim,
            own,
            quadric,
            hint: uv,
            foot,
            m,
            bend,
            off: 1.25 * (own_bend - at_edge).length() * d * d,
        });
    }
    let [s0, s1] = sides.as_slice() else {
        return Ok(false);
    };
    // the blend's centre off each foot along its normal, to the side on which the two agree
    let [r0, r1] = c.offsets;
    let [f0, f1] = c.feet;
    let (m0, m1) = (s0.m, s1.m);
    let Some((_, out0, out1)) = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        .map(|(a, b): (f64, f64)| {
            let (x, y) = (m0 * (a * r0), m1 * (b * r1));
            (((f0 + x) - (f1 + y)).length(), x, y)
        })
        .into_iter()
        .min_by(|a, b| a.0.total_cmp(&b.0))
    else {
        return Ok(false);
    };
    // how far a foot goes for a step of the centre along its face
    let ratio = |bend: Vec3, out: Vec3| 1.0 / (1.0 - bend.dot(out)).abs();
    let most = ratio(s0.bend, out0).max(ratio(s1.bend, out1)).max(1.0);
    let [d0, d1] = c.setbacks;
    let held = (HELD * d0.min(d1)).min(0.5 * tol);
    let sine = m0.cross(m1).length().min(b0.cross(b1).length());
    let share = held * sine / (32.0 * most);
    // a setback is the straight distance of an arc of at most a quarter circle
    let reach = r0.abs().max(r1.abs()).max(2.0 * d0.max(d1));
    let Some(within) = Accuracy::new(Length::from_mm(share)) else {
        return Ok(false);
    };
    for side in &sides {
        if side.off.is_nan()
            || side.off > share
            || !stays_by(curve, interval, side.quadric, share, budget, stop)?
        {
            return Ok(false);
        }
        let Some(claim) = side.claim else { continue };
        let Some(far) = foot_on(side.own, side.foot, Some(side.hint), budget, stop)? else {
            return Ok(false);
        };
        let far = far.at;
        let (lo, hi) = (claim.over().min(), claim.over().max());
        let Some(over) = Extent2d::from_bounds(
            lo.x.min(far.x),
            lo.y.min(far.y),
            hi.x.max(far.x),
            hi.y.max(far.y),
        ) else {
            return Ok(false);
        };
        match claim.follows(side.own, over, within, share / reach, budget, stop) {
            Ok(true) => {}
            Ok(false) => return Ok(false),
            Err(x) => return halted(&x).map_or(Ok(false), Err),
        }
    }
    Ok(true)
}

/// `v`, given in a reading's face order, with the face `first` names first (and back).
fn swap_first(v: [f64; 2], first: usize) -> [f64; 2] {
    if first == 0 { v } else { [v[1], v[0]] }
}

/// Each link of a chain with its chamfer measured on its faces' curves where it takes one
/// (module docs; the pin's `chain_takes_curved` in `prepare_chamfers_along`, #25592): one
/// decision for the whole chain, taken only when every link has such offsets and they agree,
/// each within half the tolerance `tol` over the chain, compared with the first size's face
/// first. Otherwise every link keeps its straight section, as the pin's do. `sizes` are the
/// links' own, in order.
///
/// # Errors
///
/// [`SizeError::ChamferThroughFace`] where a link's sizes have no chamfer on its exact
/// section, a face that bends away is in the way of it ([`blocked_by`]) and the straight
/// section's chamfer lands on that face ([`measured`]), or where the chain is measured on its
/// faces' curves and one is in the way of a link's cut there ([`in_the_way`], row `PF5108`), with
/// the size that clears them all ([`largest`]); [`SizeError::AngleNotHeld`] for a
/// distance and angle beside a face that bends in a section that is not exact (the straight
/// section would end its line on the tangent plane, row `BL30`). A link on an exact section that the chain does not take keeps
/// its straight section, as the pin's do (row `PF3040`).
///
/// Returns the warnings on the links whose faces bend on an exact section but are read on the
/// straight section, built at other sizes than asked ([`Exact::note`], row `PF4823`), in link
/// order. A conic's link on an exact section that bends is never read on the straight one: it is
/// refused [`SizeError::ConicFolds`] (row `PF6515`, the pin's #33476), since the conic of those
/// offsets is another round than the one asked.
pub(crate) fn on_chain(
    body: &Brep,
    edges: &[EdgeId],
    sizes: &[Size],
    section: Profile,
    rims: &Rims<'_>,
    measured: &mut [Measured],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<scx_brep::op::Warning>, TraceError> {
    let mut notes = Vec::new();
    // row PF1992 (D70 = B): a chamfer of distances on the chord profile is held at every
    // station, each distance along its face's section ([`Size::held_law`]); the straight
    // distances read here are not its law, and decide nothing for it
    if !matches!(section, Profile::Chord | Profile::Conic(_))
        || sizes.iter().all(|s| s.held_law(section))
    {
        // a distance and angle whose line misses a face on its link's one section is built at
        // other sizes ([`Constant::Straight`]), and says so
        // perf: such an ask reads its links' sections here and once more in its run
        for ((m, e), size) in measured.iter().zip(edges).zip(sizes) {
            if matches!(size, Size::Chamfer(Chamfer::DistanceAngle { .. }))
                && let Measure::Exact {
                    exact,
                    curved: None,
                } = link(body, *e, m, size, rims, tol, budget, stop)?
                && exact.misses()
            {
                // the conic of the straight section's offsets would be another round
                if section != Profile::Chord {
                    return Err(TraceError::Size {
                        edge: *e,
                        cause: SizeError::ConicFolds { edge: *e },
                    });
                }
                notes.extend(exact.note(tol));
            }
        }
        return Ok(notes);
    }
    let mut links = Vec::with_capacity(measured.len());
    for ((m, e), size) in measured.iter().zip(edges).zip(sizes) {
        links.push((link(body, *e, m, size, rims, tol, budget, stop)?, size, *e));
    }
    let whole = chain_takes_curved(
        links
            .iter()
            .map(|(c, _, _)| c.curved().map(|c| c.along_first)),
        0.5 * tol,
    );
    let through = links.iter().find_map(|(m, _, e)| {
        // a link the chain reads on the straight section is built at other sizes
        let asked = whole || matches!(m, Measure::Through { .. });
        Some((*e, m.through(section).filter(|_| asked)?))
    });
    if let Some((edge, face)) = through {
        let equal = |(m, size, _): &(Measure, &Size, EdgeId)| {
            matches!(size, Size::Chamfer(Chamfer::Equal(_)))
                .then(|| m.exact().copied())
                .flatten()
        };
        let sections: Option<Vec<Exact>> = links.iter().map(equal).collect();
        let fits = match sections {
            Some(s) => largest(body, &s, 0.5 * tol, budget, stop)?,
            None => None,
        };
        return Err(TraceError::Size {
            edge,
            cause: SizeError::ChamferThroughFace { edge, face, fits },
        });
    }
    for (m, (taken, size, e)) in measured.iter_mut().zip(links) {
        let inexact = matches!(taken, Measure::Straight { bent: true });
        if matches!(size, Size::Chamfer(Chamfer::DistanceAngle { .. })) && inexact {
            return Err(TraceError::Size {
                edge: e,
                cause: SizeError::AngleNotHeld { edge: e },
            });
        }
        m.curved = if whole { taken.curved() } else { None };
        if matches!((section, taken), (Profile::Conic(_), Measure::Exact { .. }))
            && m.curved
                .is_none_or(|c| !scx_surface::blend::conic_offsets_hold(c.offsets))
        {
            return Err(TraceError::Size {
                edge: e,
                cause: SizeError::ConicFolds { edge: e },
            });
        }
        // perf: one pair of offset circles met per link on an exact section read straight
        // (row PF4823), a few dozen flops
        if let (None, Measure::Exact { exact, .. }) = (m.curved, taken)
            && let Some(note) = exact.note(tol)
        {
            notes.push(note);
        }
    }
    Ok(notes)
}

/// The equal cut under the one asked, on a chain of the exact sections `links`, whose line touches
/// a face at its foot: it clears every link ([`in_the_way`]) and the chain takes it, and the next
/// `f64` up does not clear. `None` where the chain fills, where no such size is found, and where a
/// foot of it is off its face.
///
/// It is the largest that clears where one of a link's faces is straight there. With the other's
/// circle of radius `R`, the wedge `w` and `x = d / R`, the line clears while
/// `x sin(x + w) >= 1 - cos x`. No root is past `x + w = pi`, where the sine is negative. Before
/// it, `(1 - cos x) / (x sin(x + w))` has the logarithmic derivative
/// `cot(x / 2) - 1 / x - cot(x + w) > cot(x / 2) - cot x - 1 / x = 1 / sin x - 1 / x > 0`, so it
/// passes 1 once. (`w` a right angle: `(1 + x) cos x = 1`, 1.0653789897.) Two faces that both bend
/// have no such proof, and the size is only one that clears.
///
/// perf: up to some sixty halvings of a dozen flops per link, two points read on their faces per
/// link, on a refusal only.
///
/// # Errors
///
/// The budget's and the stop's, from the feet read on their faces.
fn largest(
    body: &Brep,
    links: &[Exact],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Length>, TraceError> {
    let Some(Asked::Distances([asked, _])) = links.first().map(|l| l.asked) else {
        return Ok(None);
    };
    if !links.iter().all(|l| l.cut) {
        return Ok(None);
    }
    // whether each link has a chamfer of `d` that the chain takes
    let taken = |d: f64| {
        let offsets = links.iter().map(|l| match l.at_size(d)?.1 {
            Section::Fits { offsets, .. } => Some(offsets),
            Section::NoChamfer(_) => None,
        });
        chain_takes_curved(offsets, tol)
    };
    let clears = |d: f64| {
        links
            .iter()
            .all(|l| l.at_size(d).is_some_and(|(l, _)| l.in_the_way().is_none()))
    };
    let (mut low, mut high) = (0.0, asked);
    loop {
        let mid = 0.5 * (low + high);
        if !(low < mid && mid < high) {
            break;
        }
        if clears(mid) && taken(mid) {
            low = mid;
        } else {
            high = mid;
        }
    }
    // past it the line is in a face's way: not the feet folding, or the chain's offsets parting
    if !(low > 0.0 && taken(high)) {
        return Ok(None);
    }
    for l in links {
        let Some((_, Section::Fits { feet, .. })) = l.at_size(low) else {
            return Ok(None);
        };
        let (p, [x, y]) = l.at;
        for (face, f) in [l.along, l.across].into_iter().zip(feet) {
            match scx_bodyq::face_contains(body, face, p + x * f.x + y * f.y, budget, stop) {
                Ok(true) => {}
                Err(scx_bodyq::BodyqError::Cancelled) => return Err(TraceError::Stopped),
                Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                    return Err(TraceError::Exhausted(scx_num::budget::Exhausted { limit }));
                }
                Ok(false) | Err(_) => return Ok(None),
            }
        }
    }
    Ok(Some(Length::from_mm(low)))
}

/// Whether a tangent chain whose edges' offsets on curves are `members` (`None` for an edge
/// that keeps its straight section) takes them: one decision for the whole chain, the same
/// from each of its edges (the pin's `chain_takes_curved`). Every edge has them and each
/// offset's spread over the chain is at most `tol`; an empty chain takes none.
fn chain_takes_curved(members: impl IntoIterator<Item = Option<[f64; 2]>>, tol: f64) -> bool {
    let mut low = [f64::INFINITY; 2];
    let mut high = [f64::NEG_INFINITY; 2];
    let mut any = false;
    for member in members {
        let Some(r) = member else {
            return false;
        };
        any = true;
        for ((lo, hi), x) in low.iter_mut().zip(high.iter_mut()).zip(r) {
            *lo = lo.min(x);
            *hi = hi.max(x);
        }
    }
    any && low.iter().zip(high).all(|(lo, hi)| hi - lo <= tol)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;
    use core::f64::consts::PI;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    /// Row `PF9405`: two circles of 2 through the edge, 2.4 between them there, cross again 4.8
    /// round: feet past half that have the offsets of feet as far short of the crossing.
    #[test]
    fn offsets_past_the_middle_of_two_arcs_belong_to_nearer_feet_too() {
        let (wedge, kappa) = (2.4, [0.5; 2]);
        let [a, b] = supports(wedge, kappa);
        let read = |d: f64| match offsets(wedge, kappa, Asked::Distances([d; 2])) {
            Section::Fits { offsets, .. } => offsets,
            Section::NoChamfer(why) => panic!("{d}: {why}"),
        };
        for d in [0.5, 1.0, 2.0, 2.3] {
            let ([near, _], [far, _]) = (read(d), read(4.8 - d));
            assert!((near - far).abs() < 1e-9, "{d}: {near} {far}");
            assert!(!twin_nearer(&a, &b, d, near), "{d}");
            assert!(twin_nearer(&a, &b, 4.8 - d, far), "{d}");
        }
        // two straight faces meet once
        let [a, b] = supports(wedge, [0.0; 2]);
        assert!(!twin_nearer(&a, &b, 3.0, 3.0));
    }

    /// A face that hardly bends beside an arc of 1: its centre is 1e10 and 1e12 off, and the answer
    /// is the same whichever face comes first. The mirror of [`twin_nearer`] is `x = s` but for
    /// 1e-10. In the first the point is 0.040011 along the first face, `s` 0.03998933, 2.2e-5 past it;
    /// in the second 0.93206909 to `s` 0.93203909, 3.0e-5 past. A little short of it neither is.
    #[test]
    fn a_nearer_twin_is_told_beside_a_face_that_hardly_bends_in_either_order() {
        let cases = [
            (0.04, 1e-10, [0.040_011, 0.040_011], [0.039_9; 2]),
            (
                1.2,
                1e-12,
                [0.932_069_085_967_226_3, 1.200_032],
                [0.931_9, 1.199_8],
            ),
        ];
        for (wedge, kappa, past, short) in cases {
            for (d, nearer) in [(past, true), (short, false)] {
                for (kappa, d) in [([kappa, 1.0], d), ([1.0, kappa], [d[1], d[0]])] {
                    let [ra, _] = fits(wedge, kappa, Asked::Distances(d));
                    let [a, b] = supports(wedge, kappa);
                    assert_eq!(
                        twin_nearer(&a, &b, d[0], ra),
                        nearer,
                        "{wedge} {kappa:?} {d:?}"
                    );
                }
            }
        }
        // bends of 5e-13 and 1e-5: the point is 1.19e-8 past the line (in `n . p - s`), its image
        // 2.4e-3 mm off and nearer. Without the smaller bend it would be 9.0e-9 short
        let (kappa, d) = ([5e-13, 1e-5], [93_203.908_1, 119_999.998]);
        for (kappa, d) in [(kappa, d), ([kappa[1], kappa[0]], [d[1], d[0]])] {
            let [ra, _] = fits(1.2, kappa, Asked::Distances(d));
            let [a, b] = supports(1.2, kappa);
            assert!(twin_nearer(&a, &b, d[0], ra), "{kappa:?} {d:?}");
        }
    }

    fn fits(wedge: f64, kappa: [f64; 2], asked: Asked) -> [f64; 2] {
        match offsets(wedge, kappa, asked) {
            Section::Fits { offsets, .. } => offsets,
            Section::NoChamfer(why) => panic!("no chamfer: {why}"),
        }
    }

    /// The pin's `a_knife_edge_s_feet_are_the_asked_distances_along_its_faces` (#33301), each
    /// distance along its face (ruling D59): the half-round groove's knife edge, a wall
    /// (straight) and the groove of radius 5 that meets it tangentially, bending away from it,
    /// chamfered 3 on each. The wall's foot is 3 down it; the groove's is 3 of arc round it,
    /// `0.6` rad about its axis, so `(5 sin 0.6, 5 (1 - cos 0.6))` from the edge, the chord
    /// `10 sin 0.3` from it. The chamfer is the line between them, and its offsets stand off
    /// both faces there: the point `(3, r_a)` is `r_b` out along the groove's normal at its
    /// foot, `(sin 0.6, -cos 0.6)` (away from its axis), so `r_b = 3 / sin 0.6 - 5` and
    /// `r_a = 5 (1 - cos 0.6) - r_b cos 0.6`. (The pin's straight 3 puts the groove's foot
    /// `2 asin(3 / 10)` round, `(3 sqrt(91) / 10, 9 / 10)`.) Not the ball of radius 3 that
    /// touches both (its contact on the wall is `sqrt(60) = 7.75` down).
    #[test]
    fn a_knife_edge_s_feet_are_the_asked_distances_along_its_faces() {
        let kappa = [0.0, -0.2];
        let Section::Fits {
            offsets: [ra, rb],
            setbacks,
            feet: [pa, pb],
        } = knife(kappa, [3.0, 3.0])
        else {
            panic!("no chamfer");
        };
        let (s6, c6) = fmath::sin_cos(0.6);
        let want_b = 3.0 / s6 - 5.0;
        assert!(close(rb, want_b), "{rb} vs {want_b}");
        assert!(close(ra, 5.0 * (1.0 - c6) - want_b * c6), "{ra}");
        assert!(
            close(setbacks[0], 3.0) && close(setbacks[1], 10.0 * fmath::sin(0.3)),
            "{setbacks:?}"
        );
        assert!(close(pa.x, 3.0) && pa.y.abs() < 1e-15, "{pa:?}");
        // the groove bends away from the wall, so its foot is 5 (1 - cos 0.6) off the wall's line
        assert!(
            close(pb.x, 5.0 * s6) && close(pb.y, 5.0 * (1.0 - c6)),
            "{pb:?}"
        );
        // the faces in the other order give the offsets in the other order
        let Section::Fits {
            offsets: swapped, ..
        } = knife([-0.2, 0.0], [3.0, 3.0])
        else {
            panic!("no chamfer");
        };
        assert!(
            close(swapped[0], rb) && close(swapped[1], ra),
            "{swapped:?}"
        );
        // unequal distances near enough: 3 down the wall, 3.1 round the groove; the point
        // stands off both feet by its offsets
        let Section::Fits {
            offsets: [qa, qb], ..
        } = knife(kappa, [3.0, 3.1])
        else {
            panic!("no chamfer");
        };
        assert!(qa > 0.0 && qb > 0.0, "{qa} {qb}");
        let [a, b] = supports(0.0, kappa);
        let fb = b.arc_at(3.1).unwrap();
        let p = a.point(3.0) + a.inward(3.0) * qa;
        let q = b.point(fb) + b.inward(fb) * qb;
        assert!(close(p.x, q.x) && close(p.y, q.y), "{p:?} {q:?}");
    }

    /// Brett's ruling D107 (row `PF5108`): a plate and a ball of radius 5 centred on its face,
    /// chamfered `d` on each. The line from the plate's foot `(5 + d, 0)` touches the ball at its
    /// foot where `(1 + x) cos x = 1`, `x = d / 5`: at 5.326895. A cut is refused past it, naming
    /// the ball whichever size is first; a fill is not. A knife edge between a wall and the round
    /// of radius 5 it leaves tangentially: the line touches the round at its foot where
    /// `x sin x = 1 - cos x`, `x = 2.331122`, `d` = 11.655612.
    #[test]
    fn a_cut_s_line_may_not_run_through_a_face_that_bends_away() {
        let ball = supports(0.5 * PI, [0.0, -0.2]);
        let turned = supports(0.5 * PI, [-0.2, 0.0]);
        let knife = supports(0.0, [0.0, -0.2]);
        for (at, d, on) in [
            (&ball, 5.3268, None),
            (&ball, 5.3270, Some(1)),
            (&turned, 5.3268, None),
            (&turned, 5.3270, Some(0)),
            (&knife, 11.6555, None),
            (&knife, 11.6557, Some(1)),
        ] {
            let asked = Asked::Distances([d, d]);
            assert_eq!(in_the_way(at, asked, true), on, "{d}");
            assert_eq!(in_the_way(at, asked, false), None, "{d}");
        }
        let angle = Asked::DistanceAngle {
            distance: 6.0,
            angle: 0.25 * PI,
        };
        assert_eq!(in_the_way(&ball, angle, true), None);
    }

    /// The pin's `a_knife_edge_s_sizes_with_no_chamfer` (#33301), each distance along its face
    /// (ruling D59): a distance past half its face's circle (16 round the groove of radius 5,
    /// past `5 pi`) has no foot, and distances that put the point behind a face are no chamfer
    /// either: at the edge the faces' normals are one line, so the point runs far off as the
    /// feet part (2 down the wall and 4 round the groove put it 3.06 off the wall and -2.21
    /// off the groove; 3 down the wall and 10.5 round it, 6.75 and -1.52).
    #[test]
    fn a_knife_edge_s_sizes_with_no_chamfer() {
        let kappa = [0.0, -0.2];
        assert!(matches!(knife(kappa, [3.0, 16.0]), Section::NoChamfer(_)));
        assert!(matches!(knife(kappa, [3.0, 10.5]), Section::NoChamfer(_)));
        // far down the wall and a hair round the groove: the groove's normal there crosses
        // the wall's line below the wall (its foot is behind the edge's tangent)
        assert!(matches!(knife(kappa, [9.0, 0.01]), Section::NoChamfer(_)));
        assert!(matches!(knife(kappa, [2.0, 4.0]), Section::NoChamfer(_)));
    }

    /// The pin's `a_chain_s_offsets_on_curves_are_one_decision_for_all_its_edges`: offsets of
    /// 1, 1 + 2^-16 and 1 + 2 * 2^-16 spread 2^-15, past a 2e-5 tolerance, so no edge takes
    /// them, though the middle one is within it of each of the others; the first two spread
    /// 2^-16, so both take them, whichever comes first. An edge with none keeps the whole
    /// chain straight.
    #[test]
    fn a_chain_s_offsets_on_curves_are_one_decision_for_all_its_edges() {
        let step = 1.0 / 65536.0;
        let r = |x: f64| Some([x, x + 1.0]);
        let three = [r(1.0), r(1.0 + step), r(1.0 + 2.0 * step)];
        for turn in 0..3 {
            let mut order = three;
            order.rotate_left(turn);
            assert!(!chain_takes_curved(order, 2e-5), "{order:?}");
        }
        assert!(chain_takes_curved([r(1.0), r(1.0 + step)], 2e-5));
        assert!(chain_takes_curved([r(1.0 + step), r(1.0)], 2e-5));
        assert!(!chain_takes_curved([r(1.0), None], 2e-5));
    }

    /// The pin's `straight_faces_give_the_planar_offsets`: straight supports give
    /// `crate::size`'s wedge formulas.
    #[test]
    fn straight_faces_give_the_planar_offsets() {
        let w = 0.7 * PI;
        let [r1, r2] = fits(w, [0.0, 0.0], Asked::Distances([1.0, 2.0]));
        let (s, c) = fmath::sin_cos(w);
        assert!(close(r1, (2.0 - c) / s) && close(r2, (1.0 - 2.0 * c) / s));
        let [q1, q2] = fits(
            w,
            [0.0, 0.0],
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.4,
            },
        );
        let d2 = fmath::sin(0.4) / fmath::sin(w + 0.4);
        assert!(close(q1, (d2 - c) / s) && close(q2, (1.0 - d2 * c) / s));
    }

    /// The pin's `a_sphere_s_feet_are_the_asked_distance_from_the_edge`, the distance along
    /// the face (ruling D59): on the sphere's circle r 3 the foot is 0.3 of arc round from the
    /// edge, the chord `6 sin(0.05)` from it (the pin's foot is the chord 0.3,
    /// `2 x 3 asin(0.3 / 6)` of arc round).
    #[test]
    fn a_sphere_s_feet_are_the_asked_distance_along_it_from_the_edge() {
        // a cylinder r 2 with a spherical end r 3: they meet at 131.81 degrees inside
        let w = 2.3;
        let kappa = [0.0, 1.0 / 3.0];
        let Section::Fits {
            offsets, setbacks, ..
        } = offsets(w, kappa, Asked::Distances([0.3, 0.3]))
        else {
            panic!("no chamfer");
        };
        let [ra, rb] = offsets;
        let [a, b] = supports(w, kappa);
        let on_sphere = 0.3;
        let foot = b.point(on_sphere);
        let chord = 6.0 * fmath::sin(0.05);
        assert!(close(foot.length(), chord));
        assert!(
            close(setbacks[0], 0.3) && close(setbacks[1], chord),
            "{setbacks:?}"
        );
        let pa = a.point(0.3) + a.inward(0.3) * ra;
        let pb = foot + b.inward(on_sphere) * rb;
        assert!(close(pa.x, pb.x) && close(pa.y, pb.y));
    }

    /// The point two offsets meet at stands those offsets off each face's own circle, the
    /// root nearest the straight section's point; at a bend of 1e-10 it is the two lines'
    /// point to 1e-12, where the circle's centre 1e10 away would leave about 1e-6 of it.
    #[test]
    fn offsets_meet_off_each_face_s_circle() {
        let w = 2.3;
        for kappa in [[1.0 / 3.0, 0.0], [0.0, -0.25], [0.5, 0.2], [1e-10, 0.0]] {
            let [a, b] = supports(w, kappa);
            let r = [0.4, 0.3];
            let [fa, fb] = supports(w, [0.0, 0.0]);
            let flat = offsets_meet([(&fa, r[0]), (&fb, r[1])], Vec2::new(0.0, 0.0)).unwrap();
            let p = offsets_meet([(&a, r[0]), (&b, r[1])], flat).unwrap();
            for (f, r) in [(&a, r[0]), (&b, r[1])] {
                // the foot on the face's circle, and the point `r` in from it
                let foot = f.point(f.arc_of(p).unwrap());
                let back = foot + f.inward(f.arc_of(p).unwrap()) * r;
                assert!((back - p).length() <= 1e-12, "{kappa:?}: {back:?} {p:?}");
            }
            if kappa[0] < 1e-6 && kappa[1].abs() < STRAIGHT {
                assert!((p - flat).length() <= 1e-9, "{p:?} {flat:?}");
            }
        }
    }

    /// A chamfer read on the straight section is built at the sizes the faces' curves give
    /// its offsets: on straight faces the asked ones; on the sphere-ended pin's rim (the
    /// sphere bending 1/3 towards the cylinder, wedge `acos(-2/3)`), 0.3 at 5 degrees along
    /// the sphere is built at the arc round the sphere (ruling D59) to the sphere's foot of the
    /// point that stands off both, `6 asin(c / 6)` for its chord `c` (row `PF4823`;
    /// SolidCraft's case in `tests/sc_curved_chamfers.rs`).
    #[test]
    fn a_straight_section_s_chamfer_is_built_at_its_curves_sizes() {
        let asked = Asked::DistanceAngle {
            distance: 0.3,
            angle: 5_f64.to_radians(),
        };
        let at = |kappa, wedge| Exact {
            edge: EdgeId::from_raw(0),
            along: FaceId::from_raw(0),
            across: FaceId::from_raw(1),
            at: (Point3::ORIGIN, [Vec3::X, Vec3::Y]),
            cut: true,
            wedge,
            kappa,
            asked,
        };
        let Some(Asked::DistanceAngle { distance, angle }) = at([0.0, 0.0], 2.3).built() else {
            panic!("no chamfer on straight faces");
        };
        assert!(close(distance, 0.3) && close(angle, 5_f64.to_radians()));
        let w = fmath::acos(-2.0 / 3.0);
        let Some(Asked::DistanceAngle { distance, .. }) = at([1.0 / 3.0, 0.0], w).built() else {
            panic!("no chamfer on the pin's rim");
        };
        // the sphere about (0, 3) in the section, the point 3 - r_s from its centre
        let (s, c) = fmath::sin_cos(w);
        let (d, a) = (0.3, 5_f64.to_radians());
        let on_cylinder = d * fmath::sin(a) / fmath::sin(w + a);
        let (r_s, r_c) = ((on_cylinder - d * c) / s, (d - on_cylinder * c) / s);
        let [_, b] = supports(w, [1.0 / 3.0, 0.0]);
        let p_line = b.m * r_c;
        // along the cylinder's offset line, the point 3 - r_s from the sphere's centre
        let centre = Vec2::new(0.0, 3.0);
        let dir = b.t;
        let w0 = p_line - centre;
        let half = dir.dot(w0);
        let rr = (3.0 - r_s) * (3.0 - r_s);
        let roots = [
            -half - (half * half - w0.dot(w0) + rr).sqrt(),
            -half + (half * half - w0.dot(w0) + rr).sqrt(),
        ];
        let flat = Vec2::new(0.0, r_s);
        let p = roots
            .map(|t| p_line + dir * t)
            .into_iter()
            .min_by(|x, y| (*x - flat).length().total_cmp(&(*y - flat).length()))
            .unwrap();
        let foot = centre + (p - centre) * (3.0 / (3.0 - r_s));
        let round = 6.0 * fmath::asin(foot.length() / 6.0);
        assert!((distance - round).abs() <= 1e-12, "{distance} {round}");
    }

    /// The pin's `a_slight_bend_keeps_its_rise`: 10 along a bend of 1e-10 rises
    /// `k s^2 / 2 = 5e-9` (less 2e-28), where `1 - cos(k s)` would cancel to nothing.
    #[test]
    fn a_slight_bend_keeps_its_rise() {
        let [a, _] = supports(1.0, [1e-10, 0.0]);
        let p = a.point(10.0);
        assert!((p.y - 5e-9).abs() <= 1e-12 * 5e-9, "{}", p.y);
        assert!((p.x - 10.0).abs() <= 1e-12, "{}", p.x);
    }

    /// The pin's `an_offset_past_its_face_is_negative` (#33253): distances 1 and 0.1 at a
    /// wedge of 0.3 pi on straight faces stand off at the planar offsets
    /// `((0.1 - cos w) / sin w, (1 - 0.1 cos w) / sin w)`, the first -0.603 (0.1 <
    /// cos(0.3 pi) = 0.588: the point is past the first face). On a bored ball's rim (ball
    /// radius 5 bending towards the bore by 1/5, at a wedge of acos(2/5) to the straight bore),
    /// 1 round the ball (ruling D59: 0.2 rad) and 2 down the bore stand 0.189 inside the bore:
    /// `r_b` is negative and each foot is still its point's nearest on its face's circle.
    #[test]
    fn an_offset_past_its_face_is_negative() {
        let w = 0.3 * PI;
        let (s, c) = fmath::sin_cos(w);
        let [r1, r2] = fits(w, [0.0, 0.0], Asked::Distances([1.0, 0.1]));
        assert!(
            close(r1, (0.1 - c) / s) && close(r2, (1.0 - 0.1 * c) / s),
            "{r1} {r2}"
        );
        assert!(r1 < 0.0);
        let [ra, rb] = fits(fmath::acos(0.4), [0.2, 0.0], Asked::Distances([1.0, 2.0]));
        // the feet: 1 of arc (0.2 rad) round the circle of radius 5 from the rim (2, sqrt 21),
        // and (2, sqrt 21 - 2) on the bore; the point is on the ball's radius through its foot
        // at the bore foot's height: ra = 5 (1 - z_P / z_Q), rb = rho_Q (1 - ra / 5) - 2
        let root21 = 21f64.sqrt();
        let t = fmath::atan2(root21, 2.0) - 0.2;
        let (sin_t, cos_t) = fmath::sin_cos(t);
        let (rho_q, z_q) = (5.0 * cos_t, 5.0 * sin_t);
        let want_a = 5.0 * (1.0 - (root21 - 2.0) / z_q);
        let want_b = rho_q * (1.0 - want_a / 5.0) - 2.0;
        assert!(
            close(ra, want_a) && close(rb, want_b),
            "{ra} {rb} against {want_a} {want_b}"
        );
        assert!(rb < 0.0);
    }

    /// The pin's `sizes_with_no_chamfer_on_the_section_are_not_an_error` (less its chord
    /// size, which scx has not), as of #33253, each distance along its face (ruling D59):
    /// distances 3 and 1 at a bored ball's rim (as above) stand off -1.752 from the ball and
    /// 3.723 from the bore, whose setbacks on the straight section are 3.298 and -0.287, the
    /// second behind the edge; distances 2 and 0.1 at a wedge of 0.05 pi, the first face
    /// bending towards the second by 1/2 and the second away from the first by 2, stand off
    /// -2.68 from the second face, past its circle's centre 1/2 behind it (its foot is that
    /// circle's farthest point from the point); 3.2 round a circle of radius 1 runs past half
    /// of it (`pi`); a line at 0.5 rad off a
    /// face, beside a circle of radius 0.1 bending away (no point of it higher than 0.1),
    /// misses it; a wedge outside (0, pi) has no section.
    #[test]
    fn sizes_with_no_chamfer_on_the_section_are_not_refused_here() {
        let no = |s: Section| matches!(s, Section::NoChamfer(_));
        assert!(no(offsets(
            fmath::acos(0.4),
            [0.2, 0.0],
            Asked::Distances([3.0, 1.0])
        )));
        assert!(no(offsets(
            0.05 * PI,
            [0.5, -2.0],
            Asked::Distances([2.0, 0.1])
        )));
        assert!(no(offsets(1.0, [0.0, 1.0], Asked::Distances([1.0, 3.2]))));
        assert!(no(offsets(
            0.5 * PI,
            [0.0, -10.0],
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.5,
            }
        )));
        assert!(no(offsets(4.0, [0.0, 0.0], Asked::Distances([1.0, 1.0]))));
    }

    /// The pin's `a_face_that_bends_away_is_in_the_way_of_a_chamfer_past_its_tangent`
    /// (#31445), each distance along its face (ruling D59): a ring of tube radius 3 standing
    /// square on a plate (its section bends away from the plate's normal line by 1/3) is in the
    /// way of an equal chamfer `d` wider than the root of `(d + 3) cos(d / 3) = 3`, 3.1961,
    /// where the line from the plate's foot, `d + 3` from the tube's centre, touches the tube
    /// at its foot `d / 3` rad round (the pin's straight `d` touches it at 3, 60 degrees
    /// round): short of the tube's top, past it and past the tube's far side (`3 pi`),
    /// whichever face the first size is along. Nothing is in the way of a narrower one, or
    /// where no face bends away. From 5 out the tube is seen at up to `asin(3 / 8)` = 22.02
    /// degrees.
    #[test]
    fn a_face_that_bends_away_is_in_the_way_of_a_chamfer_past_its_tangent() {
        let wedge = 0.5 * PI;
        let ring = -1.0 / 3.0;
        let on_plate = |asked| blocked_by(wedge, [0.0, ring], asked);
        let on_ring = |asked| blocked_by(wedge, [ring, 0.0], asked);
        for d in [1.0, 2.0, 3.01, 3.19] {
            assert_eq!(on_plate(Asked::Distances([d, d])), None, "{d}");
            assert_eq!(on_ring(Asked::Distances([d, d])), None, "{d}");
        }
        for d in [3.2, 4.2, 4.5, 5.0, 7.0, 9.5] {
            assert_eq!(on_plate(Asked::Distances([d, d])), Some(1), "{d}");
            assert_eq!(on_ring(Asked::Distances([d, d])), Some(0), "{d}");
        }
        assert_eq!(on_plate(Asked::Distances([5.0, 2.0])), None);
        let angle = |degrees: f64| Asked::DistanceAngle {
            distance: 5.0,
            angle: degrees.to_radians(),
        };
        assert_eq!(on_plate(angle(22.0)), None);
        assert_eq!(on_plate(angle(22.1)), Some(1));
        for kappa in [[0.0, -ring], [0.0, 0.0]] {
            assert_eq!(blocked_by(wedge, kappa, Asked::Distances([7.0, 7.0])), None);
        }
    }

    /// The pin's `offsets_give_back_their_feet` (#31445): the feet of the offsets an exact
    /// section gives are the asked setbacks, and the offsets 5 and 5 beside the ring above
    /// stand at height 5, 8 from the tube's centre, so their foot on the tube is `asin(5 / 8)`
    /// round from the edge and the one on the plate `sqrt(39) - 3 = 3.245` out.
    #[test]
    fn offsets_give_back_their_feet() {
        for (wedge, kappa, size) in [
            (1.2, [-0.05, 0.1], [2.0, 3.0]),
            (2.0, [0.0, -0.2], [1.5, 1.0]),
            (1.5, [0.0, 0.0], [2.0, 2.5]),
        ] {
            let r = fits(wedge, kappa, Asked::Distances(size));
            for on in [0, 1] {
                let s = foot_of_offsets(wedge, kappa, r, on).unwrap();
                let asked = supports(wedge, kappa)[on].arc_at(size[on]).unwrap();
                assert!(
                    (s - asked).abs() < 1e-9,
                    "{wedge} {on}: {s} against {asked}"
                );
            }
        }
        let foot = |on| foot_of_offsets(0.5 * PI, [0.0, -1.0 / 3.0], [5.0; 2], on);
        assert!(close(foot(0).unwrap(), 39.0_f64.sqrt() - 3.0));
        assert!(close(foot(1).unwrap(), 3.0 * fmath::asin(0.625)));
    }

    /// Row `PF4822`: a chamfer 5 by 5 beside the ring above is in the way of the tube, and the
    /// straight section's chamfer (offsets 5 and 5 at the right angle) lands on it 1.875 up and
    /// 0.658 in from the edge (the point at height 5, 8 from the tube's centre, has its foot
    /// `asin(5 / 8)` round the tube of radius 3); a chamfer 2 by 2 is in nobody's way.
    #[test]
    fn a_blocked_chamfer_lands_where_the_straight_section_s_foot_is() {
        let wedge = 0.5 * PI;
        let kappa = [0.0, -1.0 / 3.0];
        let (on, f) = landing(wedge, kappa, Asked::Distances([5.0, 5.0]), [5.0, 5.0]).unwrap();
        assert_eq!(on, 1);
        let turn = fmath::asin(0.625);
        // along the tube's tangent at the edge (up), and towards the plate (out)
        assert!(
            close(f.x, 3.0 * fmath::sin(turn)) && close(f.x, 1.875),
            "{f:?}"
        );
        assert!(close(f.y, -3.0 * (1.0 - fmath::cos(turn))), "{f:?}");
        assert_eq!(
            landing(wedge, kappa, Asked::Distances([2.0, 2.0]), [2.0, 2.0]),
            None
        );
    }

    /// A distance past half the first face's circle has no foot on that face, so no line leaves
    /// it: the first face is what is in the way where it bends away, and never the other one.
    #[test]
    fn a_distance_too_long_for_its_own_face_is_not_the_other_face_s_fault() {
        let asked = |distance| Asked::DistanceAngle {
            distance,
            angle: 0.25 * PI,
        };
        for other in [-0.01, 0.0, 0.01] {
            let blocked = |own, d| blocked_by(0.5 * PI, [own, other], asked(d));
            assert_eq!(blocked(-1.0, 4.0), Some(0), "{other}");
            assert_eq!(blocked(1.0, 4.0), None, "{other}");
        }
        // with a foot, a line that misses a face bending away is that face's
        assert_eq!(blocked_by(0.5 * PI, [0.0, -1.0], asked(4.0)), Some(1));
    }

    /// Row `PF3040`: SolidCraft's sphere-ended pin (a cylinder of radius 2 meeting a sphere of
    /// radius 3 at a wedge of `acos(-2/3)`, the sphere bending towards the cylinder by 1/3),
    /// its rim chamfered along the sphere at a shallow angle: 0.3 at 5 degrees and 1 at 15
    /// fold (a setback on the straight section behind the edge) and 1 at 5 misses the
    /// cylinder, and no face bends away, so none is blocked: each is read on the straight
    /// section.
    #[test]
    fn a_shallow_angle_on_the_sphere_has_no_section_chamfer_and_nothing_in_its_way() {
        let wedge = fmath::acos(-2.0 / 3.0);
        let kappa = [1.0 / 3.0, 0.0];
        for (d, degrees) in [(0.3, 5.0_f64), (1.0, 5.0), (1.0, 15.0)] {
            let asked = Asked::DistanceAngle {
                distance: d,
                angle: degrees.to_radians(),
            };
            assert!(
                matches!(offsets(wedge, kappa, asked), Section::NoChamfer(_)),
                "{d} at {degrees}"
            );
            assert_eq!(blocked_by(wedge, kappa, asked), None, "{d} at {degrees}");
        }
    }

    /// A distance and angle on a straight face beside a circle (BL30's case) ends on the
    /// circle: a right wedge, the other face the circle of radius 5 bending towards the first
    /// (centre 5 along its inward normal), distance 1 and angle 45 degrees. The far foot lies
    /// on that circle, the chamfer's line from the first foot makes 45 degrees with support 1,
    /// and the offsets' point stands `r_1` off support 1 and `r_2` inside the circle.
    #[test]
    fn a_distance_and_angle_ends_on_the_curved_face() {
        let w = 0.5 * PI;
        let kappa = [0.0, 0.2];
        let Section::Fits {
            offsets: [ra, rb],
            feet: [fa, fb],
            ..
        } = offsets(
            w,
            kappa,
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.25 * PI,
            },
        )
        else {
            panic!("no chamfer");
        };
        let [_, b] = supports(w, kappa);
        let centre = b.m * 5.0;
        let radius = |q: Vec2| (q - centre).length();
        assert!(close(fa.x, 1.0) && fa.y.abs() <= 1e-15, "{fa:?}");
        assert!(close(radius(fb), 5.0), "{fb:?}");
        let g = fb - fa;
        assert!(close(g.y, -g.x), "{g:?}");
        let p = Vec2::new(fa.x, ra);
        assert!(close(radius(p), 5.0 - rb), "{p:?} {rb}");
    }

    /// t2 1221zzSH, the converse of row `PF6215`: a rod of radius 10 along x cut by a plane
    /// leaning 45 degrees, its rim one link whose seam is at the rim's lowest point, so the
    /// link's middle is the rim's top, where the rod's section square to the rim runs along
    /// its axis and reads straight; it bends everywhere round the rim's sides. The one straight
    /// reading does not switch the link to the setbacks: held from the edge (with the seam on
    /// the rod's side, its middle is the other side, where it bends: the same answer). Nor
    /// does a budget spent before the link reads (t2 1221zzTB): its measurement carries that,
    /// and does not call the chain straight.
    #[test]
    fn a_bending_link_whose_middle_reads_straight_is_held_from_the_edge() {
        use scx_brep::Document;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let (sn, cs) = fmath::sin_cos(PI / 4.0);
        let (xa, za) = ([cs, 0.0, -sn], [sn, 0.0, cs]);
        let o = [
            -100.0 * xa[0] - 50.0 * za[0],
            -20.0,
            8.0 - 100.0 * xa[2] - 50.0 * za[2],
        ];
        for (seam, middle_straight) in [([0.0, 0.0, -1.0], true), ([0.0, 1.0, 0.0], false)] {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let rod = scx_make::cylinder(
                &frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], seam),
                mm(10.0),
                mm(80.0),
                &mut cx,
            )
            .unwrap()
            .body;
            let tool =
                scx_make::block(&frame(o, za, xa), [mm(100.0), mm(40.0), mm(100.0)], &mut cx)
                    .unwrap()
                    .body;
            let body = scx_boolean::boolean(&rod, &tool, scx_boolean::BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let rim: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    e.fins().any(|fi| {
                        matches!(body.face(fi.face).unwrap().surface(), Surface::Plane(_))
                    }) && match e.shape() {
                        EdgeShape::Curve { curve, interval } => {
                            curve.point(interval.min() + 0.5 * interval.length()).x < 20.0
                        }
                        EdgeShape::Collapsed => false,
                    }
                })
                .map(scx_brep::Edge::id)
                .collect();
            let [e] = rim[..] else {
                panic!("one rim edge: {rim:?}");
            };
            let (_, [a, b]) = crate::chain::curve_of(&body, e).unwrap();
            let mut budget = Budget::unlimited();
            let mid = crate::chain::read(&body, e, 0.5 * (a + b), &mut budget, &stop).unwrap();
            let (_, k) = bends_at(&body, e, &mid).unwrap().unwrap();
            assert_eq!(
                k.iter().all(|x| x.abs() <= STRAIGHT),
                middle_straight,
                "seam {seam:?}: the middle's bend {k:?}"
            );
            assert!(
                held_from_edge(&body, e),
                "seam {seam:?}: a bending link held by its setbacks"
            );
            let chain = crate::Chain::new(&body, &[e]).unwrap();
            let spent = crate::chain::measure_chain(&body, &chain, 1.0, &mut Budget::new(0), &stop);
            let [m] = &spent[..] else {
                panic!("one link: {}", spent.len());
            };
            assert!(matches!(m.reading, Err(TraceError::Exhausted(_))));
            assert!(m.chain_bend != crate::chain::ChainBend::Straight);
        }
    }

    /// Review 1245B: a wall counts as turned about the edge's circle (radius 10, a chamfer of 1)
    /// only where what it leans and stands off moves no foot by 1e-8. A lean of 9e-10 moves one by
    /// 9.9e-9 and passes; at a radius of 1000 it moves it by 9e-7, and its axis, met with the
    /// circle's 1 km along, stands 9e-4 off beside the edge.
    #[test]
    fn a_leaning_axis_is_charged_over_the_length_it_leans() {
        use scx_num::frame::{Frame, Sense};
        let frame = |o: Point3, lean: f64| {
            Frame::new(o, Vec3::new(lean, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.0)).unwrap()
        };
        let rod = |o: Point3, lean: f64| {
            let r = Length::from_mm(10.0);
            let c = scx_surface::Cylinder::new(frame(o, lean), r, Sense::Forward);
            Surface::Cylinder(c.unwrap())
        };
        let cap = |lean: f64| Surface::Plane(scx_surface::Plane::new(frame(Point3::ORIGIN, lean)));
        let turned =
            |s: &Surface, within: f64| turned_about(s, Point3::ORIGIN, Vec3::Z, within, 1e-8);
        let far = Point3::new(0.0, 0.0, 1e6);
        for (s, within, want, what) in [
            (rod(Point3::ORIGIN, 0.0), 11.0, true, "a rod about the axis"),
            (rod(far, 0.0), 11.0, true, "the same, its frame 1 km along"),
            (rod(Point3::ORIGIN, 9e-10), 11.0, true, "leaning"),
            (rod(Point3::ORIGIN, 9e-10), 1001.0, false, "leaning, wide"),
            (
                rod(far, 9e-10),
                11.0,
                false,
                "leaning, its frame 1 km along",
            ),
            (
                rod(Point3::new(1e-7, 0.0, 0.0), 0.0),
                11.0,
                false,
                "beside the axis",
            ),
            (cap(9e-10), 11.0, true, "a cap leaning"),
            (cap(9e-10), 1001.0, false, "a wide cap leaning"),
        ] {
            assert_eq!(turned(&s, within), want, "{what}");
        }
    }

    /// t2 1221zzTB: a link is held by its setbacks only where its faces and its edge prove them
    /// straight in the section all along it, never from straight readings.
    #[test]
    fn only_a_link_proved_straight_takes_the_setbacks() {
        use scx_curve::{Circle, Ellipse};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_surface::{Extrusion, Procedural};
        let with = Sense::Forward;
        let mm = Length::from_mm;
        let frame = |z: Vec3| Frame::new(Point3::ORIGIN, z, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let up = frame(Vec3::Z);
        let plane = |f: &Frame| Surface::Plane(scx_surface::Plane::new(*f));
        let (cap, leaning) = (plane(&up), plane(&frame(Vec3::new(1.0, 0.0, 1.0))));
        let rod = Surface::Cylinder(scx_surface::Cylinder::new(up, mm(10.0), with).unwrap());
        let cone = Surface::Cone(scx_surface::Cone::new(up, mm(10.0), 0.5, with).unwrap());
        let ball = Surface::Sphere(scx_surface::Sphere::new(up, mm(10.0), with).unwrap());
        let rim = Curve::Circle(Circle::new(up, mm(10.0), with).unwrap());
        // a plane 5e-13 off square to the axis cuts an ellipse, whose tangent leaves the
        // parallel: exactly square or not proved
        let near = plane(&frame(Vec3::new(5e-13, 0.0, 1.0)));
        // the circle of radius 10 in z = 0.001 x lies within 5e-6 of the rod, whose true cut
        // there is an ellipse: a tolerant edge may be stored so
        let tilt = frame(Vec3::new(-0.001, 0.0, 1.0));
        let tilted = plane(&tilt);
        let off = Curve::Circle(Circle::new(tilt, mm(10.0), with).unwrap());
        let under = plane(&frame(-Vec3::Z));
        let oblique = frame(Vec3::new(1.0, 0.0, 1.0));
        let oblique_rod =
            Surface::Cylinder(scx_surface::Cylinder::new(oblique, mm(10.0), with).unwrap());
        let cut = Curve::Ellipse(Ellipse::new(up, mm(14.0), mm(10.0), with).unwrap());
        let over = |a, b| Extent1d::new(a, b).unwrap();
        let wall = Extrusion::new(&cut, over(0.0, 2.0 * PI), Vec3::Z, over(0.0, 5.0)).unwrap();
        let wall = Surface::Procedural(std::sync::Arc::new(Procedural::new(wall).unwrap()));
        let ruling = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let mut wrong = Vec::new();
        for (a, b, c, straight, what) in [
            (&cap, &leaning, &ruling, true, "two planes"),
            (&rod, &cap, &rim, true, "a rod's cap"),
            (
                &rod,
                &cap,
                &cut,
                true,
                "a cap square to the rod, its curve of another kind",
            ),
            (&cone, &rod, &rim, true, "a cone on a rod"),
            (&rod, &leaning, &cut, false, "a rod cut by a leaning plane"),
            (&rod, &leaning, &ruling, false, "a flat cut along a rod"),
            (&ball, &cap, &rim, false, "a ball's cap"),
            (&rod, &near, &cut, false, "a rod cut 5e-13 off square"),
            (&cone, &near, &cut, false, "a cone cut 5e-13 off square"),
            (
                &wall,
                &near,
                &cut,
                false,
                "an extrusion cut 5e-13 off square",
            ),
            (
                &rod,
                &tilted,
                &off,
                false,
                "a rod's cut kept as a tilted circle",
            ),
            (
                &cone,
                &rod,
                &off,
                false,
                "a tilted circle on a cone and a rod",
            ),
            (&rod, &under, &rim, true, "a cap facing the other way"),
            (
                &rod,
                &oblique_rod,
                &rim,
                false,
                "a circle square to one axis only",
            ),
            (&wall, &cap, &cut, true, "an extrusion's cap"),
            (
                &wall,
                &leaning,
                &cut,
                false,
                "an extrusion cut by a leaning plane",
            ),
        ] {
            for (faces, order) in [([a, b], ""), ([b, a], ", faces swapped")] {
                if straight_along(faces, c) != straight {
                    wrong.push(format!("{what}{order}"));
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }
}
