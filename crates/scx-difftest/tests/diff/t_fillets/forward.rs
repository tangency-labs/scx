// Written for solidcorex. Apache-2.0.
//! The forward truth check of a round closed at a tangent vertex (research 80 `BL52d`,
//! `BL52e`).
//!
//! A closing piece's recorded accuracy is a backward bound (`Claim::BackwardTangent`): the
//! balls stand within it of tangent to both supports. Near an ill-conditioned tangent end
//! that does not bound how far the surface is from the true one. So every built body with
//! such a face is checked forward here, against the exact rolling-ball envelope.
//!
//! **The truth.** For two supports, each a cylinder or a cone, and a ball of radius `r`, the
//! ball's centre runs on the intersection of the supports offset by `± r` (the spine), solved
//! in closed form: one angle on one offset surface, then a quadratic along its ruling. Where
//! the spine turns back on the first one's rulings the angle no longer follows it, so it is
//! solved from the second one's as well.
//! A point `p` of the round is off the envelope by `|dist(p, spine) - r|`. Each closing face
//! takes the pair of the faces around it, and the offset signs, its middle agrees with. A rail
//! point (the grid's `v` ends) must also lie on one of the two supports.
//!
//! A cylinder's other support may be a torus of its radius whose circle touches the cylinder's
//! axis and lies in a plane along it: the two are tangent all round one circle, and they also
//! cross on a curve that meets it. With `x` from the touching point away from the torus's
//! centre, `y` along its axis and `h` along the cylinder's, the offsets by the same `±r` to `R`
//! cross where `h^2 = -4 M x` (`M` the torus's major radius) on `x^2 + y^2 = R^2`, which is
//! smooth in `a`: `h = sqrt(4 M R) sin a`, `x = -R sin^2 a`, `y = R cos a sqrt(1 + sin^2 a)`.
//!
//! A chamfer of one offset (a chord across the ball's feet) is off by how far `p` is from the
//! nearest such chord, its feet the centre's own on the two supports. Its offset is the
//! definition's, as the ask names a setback; the case's volume is what holds that.
//!
//! **The grid.** `U` rows graded cubically toward both `u` ends, where the tangent end is,
//! by `V` columns.
//!
//! **Other supports** (a plane, a net: the peg's front face and its fitted concave round,
//! row PF840). A round with no two such supports is read row by row against the two faces
//! its rails lie on, by their own nearest points: the ball's centre is the first rail's
//! point moved `r` along its face's normal, and must stand `r` from the second face and the
//! second rail's point; each point of the row must stand `r` from the centre, in the plane of
//! the centre and the two rail points (where those are further apart than the zone). So the
//! round is checked against the ball tangent to the body's own faces, whatever they are; a
//! chamfer of one offset has no truth here, and fails.
//!
//! **A held chamfer** (`Size::Chords`, row PF1992) has no ball and no offset. Its rails must lie
//! on two faces beside it and each row must run straight between its rail points. How far from the
//! edge the rails stand is not read here: the case's derived volume holds that.

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::fmath::{cos, sin};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Size};
use scx_surface::{Definition, Surface};

/// Rows along `u`, graded toward both ends.
const U: usize = 400;
/// Columns across `v`.
const V: usize = 8;
/// Spine samples on each root before the refinement.
const SPINE: usize = 720;

/// A cylinder or a cone.
#[derive(Clone, Copy)]
struct Ruled {
    /// A point of the axis.
    o: Point3,
    /// The unit axis.
    z: Vec3,
    /// The radius at `o`.
    r: f64,
    /// The radius gained for each unit along the axis: 0 for a cylinder.
    k: f64,
}

impl Ruled {
    /// The surface `d` outside this one.
    fn offset(self, d: f64) -> Self {
        Self {
            r: self.r + d * (1.0 + self.k * self.k).sqrt(),
            ..self
        }
    }

    /// The nearest point of it to `p`.
    fn foot(&self, p: Point3) -> Point3 {
        let d = p - self.o;
        let h = d.dot(self.z);
        let out = d - self.z * h;
        let rho = out.length();
        let normal = out * (1.0 / rho) - self.z * self.k;
        p - normal * ((rho - self.r - self.k * h) / (1.0 + self.k * self.k))
    }

    /// How far `p` is from it.
    fn off(&self, p: Point3) -> f64 {
        let d = p - self.o;
        let h = d.dot(self.z);
        ((d - self.z * h).length() - self.r - self.k * h).abs() / (1.0 + self.k * self.k).sqrt()
    }
}

/// A torus.
#[derive(Clone, Copy)]
struct Ring {
    /// The centre.
    o: Point3,
    /// The unit axis.
    z: Vec3,
    /// The circle's radius.
    major: f64,
    /// The tube's radius.
    minor: f64,
}

impl Ring {
    /// The nearest point of the circle to `p`.
    fn middle(&self, p: Point3) -> Point3 {
        let w = p - self.o;
        let flat = w - self.z * w.dot(self.z);
        self.o + flat * (self.major / flat.length())
    }

    /// From the centre to the cylinder's axis, where the torus has the cylinder's radius and
    /// its circle touches that axis in a plane along it.
    fn touches(&self, c: &Ruled) -> Option<Vec3> {
        let w = c.o - self.o;
        let out = w - c.z * w.dot(c.z);
        let square = c.z.dot(self.z).abs() < 1e-12 && out.dot(self.z).abs() < 1e-9;
        let same = (out.length() - self.major).abs() < 1e-9 && (self.minor - c.r).abs() < 1e-9;
        (c.k == 0.0 && square && same).then_some(out)
    }
}

/// A support read here.
#[derive(Clone, Copy)]
enum Support {
    Ruled(Ruled),
    Ring(Ring),
}

impl Support {
    /// The surface `d` outside this one.
    fn offset(self, d: f64) -> Self {
        match self {
            Self::Ruled(c) => Self::Ruled(c.offset(d)),
            Self::Ring(t) => Self::Ring(Ring {
                minor: t.minor + d,
                ..t
            }),
        }
    }

    /// The nearest point of it to `p`.
    fn foot(&self, p: Point3) -> Point3 {
        match self {
            Self::Ruled(c) => c.foot(p),
            Self::Ring(t) => {
                let m = t.middle(p);
                let w = p - m;
                m + w * (t.minor / w.length())
            }
        }
    }

    /// How far `p` is from it.
    fn off(&self, p: Point3) -> f64 {
        match self {
            Self::Ruled(c) => c.off(p),
            Self::Ring(t) => ((p - t.middle(p)).length() - t.minor).abs(),
        }
    }
}

/// Checks every closing face of `body`, a round of radius `r` or a chamfer of one offset,
/// within `zone` of the exact envelope.
///
/// # Errors
///
/// Which face is off, by how much, or why it has no truth here.
pub(super) fn check(body: &Brep, r: Option<f64>, zone: f64) -> Result<(), String> {
    let closing: Vec<_> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Procedural(p) => {
                matches!(p.definition(), Definition::Blend(b) if b.base().backward().is_some())
            }
            _ => false,
        })
        .collect();
    if closing.is_empty() {
        return Ok(());
    }
    for f in closing {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let chord = b.base().blend().section() == Section::Chord;
        let sized = b.base().blend().size();
        let r = match sized {
            Size::Constant(r) if chord => Some(r.mm()),
            _ if chord => None,
            _ => r,
        };
        let r = if matches!(sized, Size::Chords(_)) {
            None
        } else {
            Some(r.ok_or("forward: a closing round of more than one size has no truth here")?)
        };
        let around = around(body, f.id());
        let dom = f.surface().domain();
        let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (dom.u, dom.v) else {
            return Err(format!("forward: face {:?} is unbounded", f.id()));
        };
        let at = |i: usize, j: usize| {
            let x = i as f64 / U as f64;
            let g = if x < 0.5 {
                {
                    let y = 2.0 * x;
                    0.5 * y * y * y
                }
            } else {
                {
                    let y = 2.0 - 2.0 * x;
                    1.0 - 0.5 * y * y * y
                }
            };
            let uv = Point2::new(
                u.min() + (u.max() - u.min()) * g,
                v.min() + (v.max() - v.min()) * j as f64 / V as f64,
            );
            f.surface().point(uv)
        };
        let Some(r) = r else {
            held(body, f.id(), &at, zone)?;
            continue;
        };
        // the offsets the face's middle agrees with
        let mut best: Option<(Vec<Spine>, [Support; 2])> = None;
        let mut fit = f64::INFINITY;
        for (i, c1) in around.iter().enumerate() {
            for c2 in around.iter().skip(i + 1) {
                for (s1, s2) in [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)] {
                    let (a, b) = (c1.offset(s1 * r), c2.offset(s2 * r));
                    let feet = chord.then_some([*c1, *c2]);
                    let s: Vec<_> = [Spine::new(a, b, feet), Spine::new(b, a, feet)]
                        .into_iter()
                        .flatten()
                        .collect();
                    if s.is_empty() {
                        continue;
                    }
                    let e = (0..=V)
                        .map(|j| off(&s, at(U / 2, j), r))
                        .fold(0.0, f64::max);
                    if e < fit {
                        fit = e;
                        best = Some((s, [*c1, *c2]));
                    }
                }
            }
        }
        // no pair of the cylinders and cones around it holds the face's middle: its rails lie
        // on other faces (a plane, a net), so it is read against them, as one with no such
        // pair around it at all (row PF3332: the peg's front round run on past its turned
        // joint, a round between the front plane and the first round's net, beside the peg's
        // own cylinders at its vertices)
        let Some((spine, [c1, c2])) = best.filter(|_| fit <= zone) else {
            let at = |i: usize, j: usize| at(i, j);
            footed(body, f.id(), &at, (!chord).then_some(r), zone)?;
            continue;
        };
        let (mut most, mut rail) = (0.0f64, 0.0f64);
        for i in 0..=U {
            for j in 0..=V {
                let p = at(i, j);
                most = most.max(off(&spine, p, r));
                if j == 0 || j == V {
                    rail = rail.max(c1.off(p).min(c2.off(p)));
                }
            }
        }
        if !(most <= zone && rail <= zone) {
            return Err(format!(
                "forward: face {:?} is {most:e} off the envelope, its rails {rail:e} off their \
                 supports (zone {zone:e})",
                f.id()
            ));
        }
    }
    Ok(())
}

/// The cylinders and cones of the faces across `face`'s edges and at its vertices, one for
/// each surface, then the tori.
fn around(body: &Brep, face: FaceId) -> Vec<Support> {
    let mut out: Vec<Ruled> = Vec::new();
    let mut rings: Vec<(FaceId, Ring)> = Vec::new();
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let at_ends = f
        .loops()
        .flat_map(|l| l.uses())
        .flat_map(|u| u.edge().ends())
        .filter_map(|v| body.vertex(v))
        .flat_map(|v| {
            v.edges()
                .flat_map(|e| e.fins().map(|x| x.face))
                .collect::<Vec<_>>()
        });
    for id in at_ends {
        let ruled = match body.face(id).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => Ruled {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                k: 0.0,
            },
            Some(Surface::Cone(c)) => Ruled {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                k: c.slope(),
            },
            Some(Surface::Torus(t)) => {
                if rings.iter().all(|(seen, _)| *seen != id) {
                    let ring = Ring {
                        o: t.frame().origin(),
                        z: Vec3::from(t.frame().z()),
                        major: t.major().mm(),
                        minor: t.minor().mm(),
                    };
                    rings.push((id, ring));
                }
                continue;
            }
            _ => continue,
        };
        let same = out.iter().any(|d| {
            d.z.cross(ruled.z).length() < 1e-9
                && (ruled.o - d.o).cross(d.z).length() < 1e-9
                && d.off(ruled.o + ruled.z * 1.0 + perp(ruled.z) * (ruled.r + ruled.k)) < 1e-9
                && d.off(ruled.o + perp(ruled.z) * ruled.r) < 1e-9
        });
        if !same {
            out.push(ruled);
        }
    }
    let rings = rings.into_iter().map(|(_, t)| Support::Ring(t));
    out.into_iter().map(Support::Ruled).chain(rings).collect()
}

/// A unit vector square to the unit `z`.
fn perp(z: Vec3) -> Vec3 {
    let t = if z.cross(Vec3::new(1.0, 0.0, 0.0)).length() > 0.1 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x = t - z * t.dot(z);
    x * (1.0 / x.length())
}

/// `|dist(p, spine) - r|`, or with a chamfer how far `p` is from the nearest chord, on the
/// spine solved from either support.
fn off(s: &[Spine], p: Point3, r: f64) -> f64 {
    let d = s.iter().map(|s| s.dist(p)).fold(f64::INFINITY, f64::min);
    if s.iter().any(|s| s.feet.is_some()) {
        d
    } else {
        (d - r).abs()
    }
}

/// The intersection of two offset supports: the rolling ball's centre, solved from the first.
struct Spine {
    c1: Ruled,
    c2: Support,
    /// A chamfer's two supports, which its chords run between.
    feet: Option<[Support; 2]>,
    e: [Vec3; 2],
    coarse: Vec<(f64, Point3)>,
}

impl Spine {
    fn new(c1: Support, c2: Support, feet: Option<[Support; 2]>) -> Option<Self> {
        let Support::Ruled(c1) = c1 else {
            return None;
        };
        let r2 = match &c2 {
            Support::Ruled(c) => c.r,
            Support::Ring(t) => t.minor,
        };
        if c1.r <= 0.0 || r2 <= 0.0 {
            return None;
        }
        let e1 = perp(c1.z);
        let mut s = Self {
            c1,
            c2,
            feet,
            e: [e1, c1.z.cross(e1)],
            coarse: Vec::new(),
        };
        let h = core::f64::consts::TAU / SPINE as f64;
        for i in 0..SPINE {
            for root in [-1.0, 1.0] {
                let th = h * i as f64;
                if let Some(c) = s.at(th, root) {
                    s.coarse.push((th, c));
                }
            }
        }
        (!s.coarse.is_empty()).then_some(s)
    }

    /// The centre on the first offset surface's ruling at angle `th`, on `root`'s side; with a
    /// torus at `th` along the crossing, which has one side.
    fn at(&self, th: f64, root: f64) -> Option<Point3> {
        let c2 = match &self.c2 {
            Support::Ruled(c) => c,
            Support::Ring(t) => {
                let away = t.touches(&self.c1)?;
                let (s, r) = (sin(th), t.minor);
                let x = away * (1.0 - r * s * s / t.major);
                let y = t.z * (r * cos(th) * (1.0 + s * s).sqrt());
                let h = self.c1.z * ((4.0 * t.major * r).sqrt() * s);
                return (root > 0.0).then(|| t.o + x + y + h);
            }
        };
        let [e1, e2] = self.e;
        let out = e1 * cos(th) + e2 * sin(th);
        let q = self.c1.o + out * self.c1.r;
        let d = self.c1.z + out * self.c1.k;
        let w = q - c2.o;
        let (h, dh) = (w.dot(c2.z), d.dot(c2.z));
        let (a, b) = (d - c2.z * dh, w - c2.z * h);
        // `|b + a t| = R + S t`, the second offset surface's radius along the ruling
        let (rr, ss) = (c2.r + c2.k * h, c2.k * dh);
        let qa = a.dot(a) - ss * ss;
        let (qb, qc) = (2.0 * (a.dot(b) - rr * ss), b.dot(b) - rr * rr);
        let disc = qb * qb - 4.0 * qa * qc;
        if qa.abs() < 1e-12 || disc < 0.0 {
            return None;
        }
        let t = (-qb + root * disc.sqrt()) / (2.0 * qa);
        // on the nappe of each cone that holds its support
        (self.c1.r + self.c1.k * t > 0.0 && rr + ss * t > 0.0).then_some(q + d * t)
    }

    /// How far `p` is from the centre `c`, or with a chamfer from the chord of its feet.
    fn gap(&self, p: Point3, c: Point3) -> f64 {
        let Some([a, b]) = &self.feet else {
            return (p - c).length();
        };
        let (a, b) = (a.foot(c), b.foot(c));
        let (ab, ap) = (b - a, p - a);
        let along = (ap.dot(ab) / ab.dot(ab).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
        (ap - ab * along).length()
    }

    /// `p`'s distance to the spine, or to the nearest chord: the nearest coarse sample, refined.
    fn dist(&self, p: Point3) -> f64 {
        let mut best = f64::INFINITY;
        let mut near = 0.0;
        for &(th, c) in &self.coarse {
            let d = self.gap(p, c);
            if d < best {
                best = d;
                near = th;
            }
        }
        // refined on both roots: near a tangent point the roots cross, and the nearest
        // sample may lie on the other
        let h = core::f64::consts::TAU / SPINE as f64;
        for root in [-1.0, 1.0] {
            let d = |th: f64| self.at(th, root).map_or(f64::INFINITY, |c| self.gap(p, c));
            let (mut lo, mut hi) = (near - 2.0 * h, near + 2.0 * h);
            for _ in 0..80 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            best = best.min(d(0.5 * (lo + hi)));
        }
        best
    }
}

/// How far `p` is from its nearest point on `s`, and that point's parameters.
fn near(s: &Surface, p: Point3) -> Option<(f64, Point2)> {
    let foot = *s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?
        .foot();
    Some((foot.distance, foot.at))
}

/// The surfaces of the two faces beside `face` its rails lie on at its middle, `at` its grid.
fn rail_faces(
    body: &Brep,
    face: FaceId,
    at: &dyn Fn(usize, usize) -> Point3,
) -> Option<[Surface; 2]> {
    // the faces beside it, and the one each rail lies on
    let f = body.face(face)?;
    let mut beside: Vec<FaceId> = f
        .loops()
        .flat_map(|l| l.uses())
        .flat_map(|u| u.edge().ends())
        .filter_map(|v| body.vertex(v))
        .flat_map(|v| {
            v.edges()
                .flat_map(|e| e.fins().map(|x| x.face))
                .collect::<Vec<_>>()
        })
        .filter(|&g| g != face)
        .collect();
    beside.sort_unstable();
    beside.dedup();
    let on = |p: Point3| {
        beside
            .iter()
            .filter_map(|&g| {
                let s = body.face(g)?.surface();
                near(s, p).map(|(d, _)| (d, g))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
    };
    let ((_, g1), (_, g2)) = (on(at(U / 2, 0))?, on(at(U / 2, V))?);
    if g1 == g2 {
        return None;
    }
    Some([
        body.face(g1)?.surface().clone(),
        body.face(g2)?.surface().clone(),
    ])
}

/// [`check`] of a chamfer held at its distances (module docs, "A held chamfer").
fn held(
    body: &Brep,
    face: FaceId,
    at: &dyn Fn(usize, usize) -> Point3,
    zone: f64,
) -> Result<(), String> {
    let none = || format!("forward: face {face:?} has no two faces its rails lie on");
    let [s1, s2] = rail_faces(body, face, at).ok_or_else(none)?;
    let (mut most, mut rail) = (0.0f64, 0.0f64);
    for i in 0..=U {
        let (a, b) = (at(i, 0), at(i, V));
        let (Some((da, _)), Some((db, _))) = (near(&s1, a), near(&s2, b)) else {
            return Err(none());
        };
        rail = rail.max(da).max(db);
        let ab = b - a;
        let long = ab.length_squared();
        for j in 1..V {
            let ap = at(i, j) - a;
            let along = if long > 0.0 {
                (ap.dot(ab) / long).clamp(0.0, 1.0)
            } else {
                0.0
            };
            most = most.max((ap - ab * along).length());
        }
    }
    if most <= zone && rail <= zone {
        Ok(())
    } else {
        Err(format!(
            "forward: face {face:?} is {most:e} off its rails' chords, its rails {rail:e} off their \
             faces"
        ))
    }
}

/// [`check`] of the round `face` by its rails' faces' own nearest points (module docs, "Other
/// supports"): `at(i, j)` is the grid's point, `r` the ball's radius (`None` for a chamfer).
fn footed(
    body: &Brep,
    face: FaceId,
    at: &dyn Fn(usize, usize) -> Point3,
    r: Option<f64>,
    zone: f64,
) -> Result<(), String> {
    let none = || format!("forward: face {face:?} has no two supports with a truth here around it");
    let r = r.ok_or_else(none)?;
    let [s1, s2] = rail_faces(body, face, at).ok_or_else(none)?;
    let (mut most, mut rail) = (0.0f64, 0.0f64);
    for i in 0..=U {
        let (a, b) = (at(i, 0), at(i, V));
        let (Some((da, ua)), Some((db, _))) = (near(&s1, a), near(&s2, b)) else {
            return Err(none());
        };
        rail = rail.max(da).max(db);
        let n = s1
            .normal(ua, [Approach::Above; 2])
            .ok_or_else(none)?
            .as_vec();
        // the centre on the side that stands `r` from the second face and from the second
        // rail's point: where both sides stand `r` from the second face's surface (row
        // PF1602: the raked wedge's round from the crossing onto the top plane, the first
        // face's normal there square to the second's axis), the rail's point decides
        let mut best = (f64::INFINITY, a);
        for c in [a + n * r, a - n * r] {
            if let Some((d, _)) = near(&s2, c) {
                let e = (d - r).abs().max(((b - c).length() - r).abs());
                if e < best.0 {
                    best = (e, c);
                }
            }
        }
        let (spine, c) = best;
        most = most.max(spine);
        let plane = (a - c).cross(b - c);
        let flat = (b - a).length() > zone && plane.length() > 0.0;
        for j in 0..=V {
            let p = at(i, j);
            most = most.max(((p - c).length() - r).abs());
            if flat {
                most = most.max((p - c).dot(plane).abs() / plane.length());
            }
        }
    }
    if !(most <= zone && rail <= zone) {
        return Err(format!(
            "forward: face {face:?} is {most:e} off the ball on its faces, its rails {rail:e} off \
             them (zone {zone:e})"
        ));
    }
    Ok(())
}
