// Written for solidcorex. Apache-2.0.
//! The inward sharp shell of a body read as a union of terms of its faces' sides
//! (research 80 `OF15`): where the face-by-face offset changes topology on a body with a
//! concave edge, so it is not the intersection of its sides (`regions`), not revolved and not
//! a prism.
//!
//! Each face's surface bounds a side `L_f` on its material side: a plane's half-space, the
//! inside or outside of a cylinder, cone or sphere. At a convex edge the body is locally
//! `L_f ∩ L_g`; at a concave one `L_f ∪ L_g`. So the body is read as the union of the terms
//! `T_D = ∩ L_f (f ∉ D)`, one per way `D` of dropping one side of every concave edge
//! (Shapiro and Vossler's construction of a body as a Boolean of its faces' half-spaces,
//! restricted to the faces' own sides: no separating half-space is added).
//!
//! **Certificate.** A term is kept only when the Boolean proves it inside the body
//! (`T − body` empty), and the reading only when the kept terms cover it (`body − ∪ T`
//! empty). Then `body = ∪ T` exactly, each side read once per term. Both are topological
//! (the result has no face), not comparisons of volume. Points of the body's own boundary
//! are tried first ([`Samples`]): they only drop a term or give up the reading, where the
//! Boolean would leave a remainder.
//!
//! **Cavity.** The sharp inward offset by the wall is the same union with every closed
//! face's side moved by the wall into the material: a moved side meets its neighbours by
//! extension (∩ at a convex edge, ∪ at a concave one), and a face whose moved side no
//! longer reaches the body's moved boundary drops out (a step face that vanishes). An open
//! face's side that holds the whole body (in no concave edge, so in every term) is dropped
//! from the cavity (a plane, with a sphere or ring torus in the body, is moved out instead),
//! so the cavity runs out through it; an open plane that meets another side in a concave
//! edge is kept un-moved in the terms that hold it so its term's cavity opens cleanly through
//! it without crossing into another term's wall. The shell is the body less the cavity.
//!
//! A body that needs a side no face lies on (a cylinder face that is half a turn, its ends
//! tangent to planes) fails the certificate, and the caller keeps its refusal: never a
//! wrong body. Every side is a plane, cylinder, cone, sphere or ring torus; at most
//! [`MAX_CONCAVE`] concave edge pairs (so at most 16 terms). A Boolean failure in the reading or
//! the shell's cavity gives `None` (the stop and the budget are passed on); after a proved
//! reading, [`inset`]'s failures are errors.
//!
//! **More terms.** A shell every other route refused is read once more ([`by_more_terms`],
//! [`Reach::More`]): with more concave pairs, whose terms are then those of the at most
//! [`MAX_TERMS`] minimal vertex covers, and with open planes in concave pairs. No other caller
//! reads so far, so what they build does not depend on it.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanError, BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, Fin, Origin};
use scx_make::{MakeError, block, cone, cylinder, sphere, torus};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Offset;
use crate::regions::{outward, transplant};
use crate::shell::{Outer, Shelled, solid_boolean as boolean};

/// The angle below which two faces are tangent (no convexity).
const SMOOTH: f64 = 1e-4;

/// The most concave side pairs of which every choice is a term (`2^4` terms at most).
const MAX_CONCAVE: usize = 4;

/// The most minimal vertex covers (terms) enumerated for more concave side pairs than that.
const MAX_TERMS: usize = 16;

/// The most recursive search steps allowed while enumerating minimal vertex covers.
const MAX_STEPS: usize = 256;

/// How far [`read`] goes (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// At most [`MAX_CONCAVE`] concave pairs, no open side in one.
    Few,
    /// Only a body past that: more pairs, or open planes in them.
    More,
}

/// The sides each term drops: one of every concave pair, chosen in every way.
///
/// Not only the least such sets: a set that drops more leaves a larger term, and a body may need
/// it. In a U section the floor's side alone leaves the overlap of the two arms' sides, which is
/// empty; the floor's and one arm's leave the other arm.
fn choices(pairs: &[(usize, usize)]) -> BTreeSet<BTreeSet<usize>> {
    (0..1_u32 << pairs.len())
        .map(|mask| {
            pairs
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| if mask >> i & 1 == 1 { b } else { a })
                .collect()
        })
        .collect()
}

/// All minimal vertex covers of `pairs` (each a set of sides whose removal leaves no concave
/// pair), or `None` if the search exceeds `limit` covers or [`MAX_STEPS`] steps.
fn covers(pairs: &[(usize, usize)], limit: usize) -> Option<Vec<BTreeSet<usize>>> {
    fn go(
        pairs: &[(usize, usize)],
        cur: &mut BTreeSet<usize>,
        out: &mut Vec<BTreeSet<usize>>,
        limit: usize,
        steps: &mut usize,
    ) -> bool {
        if out.iter().any(|prev| prev.is_subset(cur)) {
            return true;
        }
        if *steps >= MAX_STEPS {
            return false;
        }
        *steps += 1;
        // Pick the highest-degree vertex among uncovered edges (ties broken by smallest id) so
        // bipartite and multi-edge joins collapse in a few branches.
        let mut degrees: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &(a, b) in pairs {
            if !cur.contains(&a) && !cur.contains(&b) {
                degrees.entry(a).or_default().push(b);
                degrees.entry(b).or_default().push(a);
            }
        }
        let Some((v, nbrs)) = degrees
            .into_iter()
            .max_by(|(va, na), (vb, nb)| na.len().cmp(&nb.len()).then_with(|| vb.cmp(va)))
        else {
            out.retain(|prev| !cur.is_subset(prev));
            if out.len() >= limit {
                return false;
            }
            out.push(cur.clone());
            return true;
        };
        // Branch 1: exclude `v`, forcing all uncovered neighbours of `v` into the cover.
        for &u in &nbrs {
            cur.insert(u);
        }
        let ok = go(pairs, cur, out, limit, steps);
        for &u in &nbrs {
            cur.remove(&u);
        }
        if !ok {
            return false;
        }
        // Branch 2: include `v` in the cover.
        cur.insert(v);
        let ok = go(pairs, cur, out, limit, steps);
        cur.remove(&v);
        ok
    }
    let mut out: Vec<BTreeSet<usize>> = Vec::new();
    let mut cur = BTreeSet::new();
    let mut steps = 0usize;
    go(pairs, &mut cur, &mut out, limit, &mut steps).then_some(out)
}

/// Whether the unit directions `a` and `b` lie along one line (either way).
fn along(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= 1e-12
}

/// Whether the surfaces of the moved sides `a` and `b` of a concave join provably part
/// (PF1700): then no extension of the two faces meets, and the sharp wall's faces change
/// topology there. Decided in closed form for the cylinders of one direction (their
/// sections are circles: they cross when the axes are at least `|r1 - r2|` and at most
/// `r1 + r2` apart) and for a plane along a cylinder's axis (it crosses the cylinder when the
/// axis is at most `r` from it); every other pair, and a side the wall takes whole (radius
/// not above zero), is not decided here (`false`). `tol` is the body's coincidence: how far past a
/// touch they lie; below zero, a touch that near has parted.
fn parted(a: Side, b: Side, tol: f64) -> bool {
    let cylinder = |s: Side| match s {
        Side::Round { o, z, r0, k, .. } if k == 0.0 && r0 > 0.0 => Some((o, z, r0)),
        _ => None,
    };
    let plane_and_cylinder = |p: Side, c: Side| match (p, cylinder(c)) {
        (Side::Plane { p, n }, Some((o, z, r))) if n.dot(z).abs() <= 1e-12 => {
            (o - p).dot(n).abs() > r + tol
        }
        _ => false,
    };
    match (cylinder(a), cylinder(b)) {
        (Some((o1, z1, r1)), Some((o2, z2, r2))) if along(z1, z2) => {
            let d = o2 - o1;
            let apart = (d - z1 * d.dot(z1)).length();
            apart > r1 + r2 + tol || apart < (r1 - r2).abs() - tol
        }
        (Some(_), Some(_)) => false,
        _ => plane_and_cylinder(a, b) || plane_and_cylinder(b, a),
    }
}

/// A face's side, its material where the inequality holds. `own` is the face's frame, whose
/// seam a solid of the side then has: in a body with a sphere face, for the solids compared
/// with the body itself. The curve two round sides meet in is then parted where the body's
/// edge is, and no end of one lies inside the other, which the Boolean does not read on a
/// traced curve. A moved side has none.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `(q - p) . n <= 0`, `n` the unit normal away from the material.
    Plane { p: Point3, n: Vec3 },
    /// Inside (`inside`) or outside the round of radius `r0 + k v` about the axis through
    /// `o` along the unit `z`, `v = (q - o) . z`.
    Round {
        o: Point3,
        z: Vec3,
        r0: f64,
        k: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ball of radius `r` about `o`.
    Ball {
        o: Point3,
        r: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ring torus whose tube of radius `minor` circles the
    /// axis through `o` along the unit `z` at `major`.
    Ring {
        o: Point3,
        z: Vec3,
        major: f64,
        minor: f64,
        inside: bool,
        own: Option<Frame>,
    },
}

impl Side {
    /// The side moved by `w > 0` into its material.
    fn moved(self, w: f64) -> Self {
        match self {
            Self::Plane { p, n } => Self::Plane { p: p - n * w, n },
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let dr = w * (1.0 + k * k).sqrt();
                Self::Round {
                    o,
                    z,
                    r0: if inside { r0 - dr } else { r0 + dr },
                    k,
                    inside,
                    own: None,
                }
            }
            Self::Ball { o, r, inside, .. } => Self::Ball {
                o,
                r: if inside { r - w } else { r + w },
                inside,
                own: None,
            },
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => Self::Ring {
                o,
                z,
                major,
                minor: if inside { minor - w } else { minor + w },
                inside,
                own: None,
            },
        }
    }

    /// Forgets the face's frame.
    const fn unframe(&mut self) {
        if let Self::Round { own, .. } | Self::Ball { own, .. } | Self::Ring { own, .. } = self {
            *own = None;
        }
    }

    /// How far inside the side `q` lies (negative outside it).
    fn depth(&self, q: Point3) -> f64 {
        let signed = |d: f64, inside: bool| if inside { d } else { -d };
        match *self {
            Self::Plane { p, n } => -(q - p).dot(n),
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed((r0 + k * v - rho) / (1.0 + k * k).sqrt(), inside)
            }
            Self::Ball { o, r, inside, .. } => signed(r - (q - o).length(), inside),
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed(minor - scx_num::fmath::hypot(rho - major, v), inside)
            }
        }
    }

    /// Whether `self` and `other` are one side, to `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        let par = |a: Vec3, b: Vec3| along(a, b) && a.dot(b) > 0.0;
        match (*self, *other) {
            (Self::Plane { p, n }, Self::Plane { p: q, n: m }) => {
                par(n, m) && (q - p).dot(n).abs() <= tol
            }
            (
                Self::Round {
                    o,
                    z,
                    r0,
                    k,
                    inside,
                    ..
                },
                Self::Round {
                    o: o2,
                    z: z2,
                    r0: r2,
                    k: k2,
                    inside: i2,
                    ..
                },
            ) => {
                let d = o2 - o;
                let along = d.dot(z);
                inside == i2
                    && par(z, z2)
                    && (d - z * along).length() <= tol
                    && (k - k2).abs() <= 1e-12
                    && (r0 + k * along - r2).abs() <= tol
            }
            (
                Self::Ball { o, r, inside, .. },
                Self::Ball {
                    o: o2,
                    r: r2,
                    inside: i2,
                    ..
                },
            ) => inside == i2 && (o2 - o).length() <= tol && (r - r2).abs() <= tol,
            (
                Self::Ring {
                    o,
                    z,
                    major,
                    minor,
                    inside,
                    ..
                },
                Self::Ring {
                    o: o2,
                    z: z2,
                    major: m2,
                    minor: n2,
                    inside: i2,
                    ..
                },
            ) => {
                inside == i2
                    && (par(z, z2) || par(z, -z2))
                    && (o2 - o).length() <= tol
                    && (major - m2).abs() <= tol
                    && (minor - n2).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The side face `face` bounds; `None` for a surface other than a plane, cylinder, cone,
/// sphere or ring torus.
fn side_of(face: Face<'_>) -> Option<Side> {
    let (q, n) = outward(face)?;
    // A cone's `v` runs along its frame's z times its sense (a reversed cone's runs down
    // that z), and its radius is `r0 + k v`: the side's axis is that direction.
    let (frame, r0, k, sense) = match face.surface() {
        Surface::Plane(_) => return Some(Side::Plane { p: q, n }),
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0, 1.0),
        Surface::Cone(c) => (*c.frame(), c.radius().mm(), c.slope(), c.sense().sign()),
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            return Some(Side::Ball {
                o,
                r: s.radius().mm(),
                inside: (q - o).dot(n) > 0.0,
                own: Some(*s.frame()),
            });
        }
        // A ring torus (no pole): inside its tube where the outward normal points away from
        // the tube's circle.
        Surface::Torus(k) if k.pole().is_none() => {
            let f = *k.frame();
            let (o, z, major) = (f.origin(), f.z().as_vec(), k.major().mm());
            let d = q - o;
            let radial = d - z * d.dot(z);
            let centre = o + radial.normalized()?.as_vec() * major;
            return Some(Side::Ring {
                o,
                z,
                major,
                minor: k.minor().mm(),
                inside: (q - centre).dot(n) > 0.0,
                own: Some(f),
            });
        }
        _ => return None,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec() * sense);
    let radial = (q - o) - z * (q - o).dot(z);
    Some(Side::Round {
        o,
        z,
        r0,
        k,
        inside: radial.dot(n) > 0.0,
        own: Some(frame),
    })
}

/// Whether every fin is a sphere face's.
fn on_sphere(body: &Brep, mut fins: impl Iterator<Item = Fin>) -> bool {
    fins.all(|f| {
        body.face(f.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    })
}

/// A frame at `origin` with the unit `z`.
fn frame_along(origin: Point3, z: Vec3) -> Option<Frame> {
    let hint = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(origin, z, hint)
}

/// A frame or solid of a side that does not build: the side's closed form is read from a
/// face of the body, so it always has a frame and positive size; not building is a defect.
const fn unmade() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// A maker's refusal of a side's solid: the stop and a spent budget are passed on, anything else is [`unmade`].
fn made_err(e: &MakeError) -> OffsetError {
    OffsetError::of_spent(e.kind()).unwrap_or_else(unmade)
}

/// A Boolean's refusal of the terms: the stop and the budget are passed on, any other is
/// the Boolean's own, as a context frame.
fn boolean_err(e: BooleanError) -> OffsetError {
    match e {
        BooleanError::Cancelled => OffsetError::Stopped,
        BooleanError::Exhausted { .. } => OffsetError::Exhausted,
        e => OffsetError::Boolean(e),
    }
}

/// A step of the reading: the stop and the budget are passed on; any other refusal leaves
/// the reading unproved (`Ok(None)`), as in [`by_terms`].
fn unproved<T>(r: Result<T, OffsetError>) -> Result<Option<T>, OffsetError> {
    match r {
        Ok(t) => Ok(Some(t)),
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The box `bx` as a block.
fn box_solid(bx: &Extent3d, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let (lo, hi) = (bx.min(), bx.max());
    let fr = frame_along(lo, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?;
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    block(&fr, size, cx)
        .map(|m| m.body)
        .map_err(|e| made_err(&e))
}

/// What a side holds of the box.
enum Piece {
    /// Nothing of it (a round wholly past its apex).
    Empty,
    /// A solid covering the side's part of the box.
    Solid(Brep),
}

/// A solid holding exactly the side `s`'s part of the box `bx` (of half-diagonal `big`);
/// a solid that does not build is [`unmade`], a Boolean's refusal [`boolean_err`].
fn side_solid(
    s: Side,
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match s {
        Side::Plane { p, n } => {
            let fr = frame_along(p, -n).ok_or_else(unmade)?;
            let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
            let fr = Frame::new(p - x * big - y * big, -n, x).ok_or_else(unmade)?;
            let size = Length::from_mm(2.0 * big);
            block(&fr, [size; 3], cx)
                .map(|m| Piece::Solid(m.body))
                .map_err(|e| made_err(&e))
        }
        Side::Round {
            o,
            z,
            r0,
            k,
            inside,
            own,
        } => {
            let (lo, hi) = (bx.min(), bx.max());
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let a = (c - o).dot(z);
                v = [v[0].min(a), v[1].max(a)];
            }
            let (mut a, mut b) = (v[0] - 1.0, v[1] + 1.0);
            let r = |t: f64| r0 + k * t;
            let floor = cx.doc.resolution().zone().mm();
            // Keep the nappe where the radius is positive; an end at the apex is a point.
            let mut apex = [false; 2];
            if k != 0.0 {
                let va = -r0 / k;
                if va > a && va < b {
                    if k > 0.0 {
                        a = va;
                        apex[0] = true;
                    } else {
                        b = va;
                        apex[1] = true;
                    }
                }
            }
            let inner = if r(a).max(r(b)) <= floor || b - a <= floor {
                None
            } else {
                let fr = match own {
                    Some(f) => Frame::new(o + z * a, z, f.x().as_vec()).ok_or_else(unmade)?,
                    None => frame_along(o + z * a, z).ok_or_else(unmade)?,
                };
                let h = Length::from_mm(b - a);
                let made = if k == 0.0 {
                    cylinder(&fr, Length::from_mm(r0), h, cx)
                        .map_err(|e| made_err(&e))?
                        .body
                } else {
                    let end = |t: f64, at: bool| Length::from_mm(if at { 0.0 } else { r(t) });
                    cone(&fr, [end(a, apex[0]), end(b, apex[1])], h, cx)
                        .map_err(|e| made_err(&e))?
                        .body
                };
                Some(made)
            };
            held(inner, inside, bx, report, cx)
        }
        Side::Ball { o, r, inside, own } => {
            let inner = if r <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?,
                };
                Some(
                    sphere(&fr, Length::from_mm(r), cx)
                        .map_err(|e| made_err(&e))?
                        .body,
                )
            };
            held(inner, inside, bx, report, cx)
        }
        Side::Ring {
            o,
            z,
            major,
            minor,
            inside,
            own,
        } => {
            let inner = if minor <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, z).ok_or_else(unmade)?,
                };
                Some(
                    torus(&fr, Length::from_mm(major), Length::from_mm(minor), cx)
                        .map_err(|e| made_err(&e))?
                        .body,
                )
            };
            held(inner, inside, bx, report, cx)
        }
    }
}

/// The part of the box `bx` inside the solid `inner` (`None` when it is empty), or outside it.
fn held(
    inner: Option<Brep>,
    inside: bool,
    bx: &Extent3d,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match (inside, inner) {
        (true, None) => Ok(Piece::Empty),
        (true, Some(s)) => Ok(Piece::Solid(s)),
        (false, None) => box_solid(bx, cx).map(Piece::Solid),
        (false, Some(s)) => {
            let all = box_solid(bx, cx)?;
            let d = boolean(&all, &s, BooleanOp::Subtract, cx).map_err(boolean_err)?;
            report.extend(d.report);
            Ok(Piece::Solid(d.body))
        }
    }
}

/// Points of a body's boundary, each with its accuracy: the vertices and the edges' middles.
///
/// They only ever refuse. One strictly inside every side of a term has a neighbourhood in
/// the term, and the body's complement enters it: the term is not inside the body. One
/// outside every term is body the terms do not cover. Each is past its accuracy and twice
/// the resolution, so the Booleans of the certificate would leave a remainder there too.
struct Samples(Vec<(Point3, f64)>);

impl Samples {
    fn of(body: &Brep) -> Self {
        let tol = 2.0 * body.resolution().zone().mm();
        let mut at: Vec<(Point3, f64)> = body
            .vertices()
            .map(|v| {
                (
                    v.point(),
                    tol + v.accuracy().map_or(0.0, |r| r.acc.length().mm()),
                )
            })
            .collect();
        at.extend(body.edges().filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let acc = tol + e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            Some((curve.point(interval.mid()), acc))
        }));
        Self(at)
    }

    /// Whether a point lies strictly inside every side of the term.
    fn leave(&self, term: &[Side]) -> bool {
        self.0
            .iter()
            .any(|&(q, m)| term.iter().all(|s| s.depth(q) > m))
    }

    /// Whether every point lies in one of `terms`, to its margin.
    fn covered(&self, terms: &[(Vec<usize>, Vec<Side>)]) -> bool {
        self.0.iter().all(|&(q, m)| {
            terms
                .iter()
                .any(|(_, t)| t.iter().all(|s| s.depth(q) >= -m))
        })
    }
}

/// The intersection of `sides` with the box, with its Boolean work; `Ok(None)` when it is
/// empty.
///
/// # Errors
///
/// A side's solid that does not build ([`unmade`], [`made_err`]) or a Boolean's refusal
/// ([`boolean_err`]).
fn term(
    sides: &[Side],
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc = box_solid(bx, cx)?;
    for &s in sides {
        let solid = match side_solid(s, bx, big, report, cx)? {
            Piece::Empty => return Ok(None),
            Piece::Solid(b) => b,
        };
        let d = boolean(&acc, &solid, BooleanOp::Intersect, cx).map_err(boolean_err)?;
        report.extend(d.report);
        if empty(&d.body) {
            return Ok(None);
        }
        acc = d.body;
    }
    Ok(Some(acc))
}

fn empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// `a op b`, with its work.
///
/// # Errors
///
/// The Boolean's refusal ([`boolean_err`]).
fn op(
    a: &Brep,
    b: &Brep,
    o: BooleanOp,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Brep, OffsetError> {
    let d = boolean(a, b, o, cx).map_err(boolean_err)?;
    report.extend(d.report);
    Ok(d.body)
}

/// The union of `terms`, each a list of sides, in the box (`None` when every one is empty).
///
/// # Errors
///
/// As [`term`] and [`op`].
fn union_of(
    terms: &[Vec<Side>],
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc: Option<Brep> = None;
    for t in terms {
        let Some(solid) = term(t, bx, big, report, cx)? else {
            continue;
        };
        acc = Some(match acc {
            None => solid,
            Some(prev) => op(&prev, &solid, BooleanOp::Union, report, cx)?,
        });
    }
    Ok(acc)
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, read as a union
/// of terms of its faces' sides (module docs); `None` when the reading is not proved.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the certificate and the cavity's Booleans.
pub(crate) fn by_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    sampled(body, opened, outer, (t, Reach::Few), Samples::of, cx)
}

/// [`by_terms`] of a body it does not read: with more concave pairs, or with open planes in them
/// (module docs). For a shell every other route refused.
///
/// # Errors
///
/// As [`by_terms`].
pub(crate) fn by_more_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    sampled(body, opened, outer, (t, Reach::More), Samples::of, cx)
}

/// `body` read as the union of the kept terms of its faces' sides (module docs) with `opened`
/// faces open, for the inward wall `t < 0`, where every side is a plane: its sides, each term
/// as a convex piece of them and the concave pairs ([`crate::reach::Pieces`]), for the reach
/// of its extended offset, measured whole (row PF6299: an L prism's legs, whose walls meet
/// together). `None` where the reading is not proved, the body is one term (convex:
/// `crate::reach::convex_reach` reads it) or a side is not a plane.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the
/// certificate's Booleans.
pub(crate) fn plane_pieces(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::reach::Pieces>, OffsetError> {
    if !body
        .faces()
        .all(|f| matches!(f.surface(), Surface::Plane(_)))
    {
        return Ok(None);
    }
    let Some(Reading {
        sides,
        of_face,
        joins,
        pairs,
        kept,
        ..
    }) = read(body, opened, (t, Reach::Few), Samples::of, cx)?
    else {
        return Ok(None);
    };
    if joins == 0 {
        return Ok(None);
    }
    let sides: Option<Vec<crate::reach::PlaneSide>> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| match *s {
            Side::Plane { p, n } => Some((
                n,
                p.to_vec(),
                of_face
                    .iter()
                    .filter(|&(_, &j)| j == i)
                    .map(|(&f, _)| f)
                    .collect(),
            )),
            _ => None,
        })
        .collect();
    Ok(sides.map(|sides| crate::reach::Pieces {
        sides,
        terms: kept,
        pairs,
    }))
}

/// A body proved to be the union of the kept terms of its faces' sides (module docs).
struct Reading {
    /// The sides, each once.
    sides: Vec<Side>,
    /// Each face's side.
    of_face: BTreeMap<FaceId, usize>,
    /// The open faces' sides, and those among them that meet another open side in a concave edge
    /// (kept un-moved in each term that holds them, rather than dropped, so one term's cavity
    /// cannot reach past its opening into another term's wall).
    open: BTreeSet<usize>,
    concave_open: BTreeSet<usize>,
    /// The concave side pairs: none for a body that is the intersection of its sides.
    joins: usize,
    /// The concave side pairs, by side.
    pairs: Vec<(usize, usize)>,
    /// The terms proved inside the body that cover it, by side.
    kept: Vec<Vec<usize>>,
    /// The box every term is read in, past the wall.
    bx: Extent3d,
    /// Twice the box's diagonal: a plane side's block.
    big: f64,
    /// The convexity reads' and the certificate's work. Only the work: the certificate's
    /// Booleans are read for emptiness and their bodies dropped, so what they report is not
    /// of the result (a step's report follows its body, row `PF3482`).
    work: u64,
}

/// [`by_terms`] with the points tried before the certificate, which alone accepts.
fn sampled(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    (t, reach): (f64, Reach),
    samples: fn(&Brep) -> Samples,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let Some(Reading {
        sides,
        open,
        concave_open,
        kept,
        bx,
        big,
        work,
        ..
    }) = read(body, opened, (t, reach), samples, cx)?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(work);
    // The cavity: the kept terms with the closed sides moved by the wall, an open side that
    // holds the whole body dropped, and an open side meeting another open side in a concave edge
    // kept un-moved so its term's cavity opens cleanly through it without entering another term's
    // wall. With a sphere the cavity then runs on over the ball's far side past the opening; it
    // is the same in the body (every term, so the body, is inside the open plane). The open
    // plane was moved out by the wall here while the Boolean refused that union (PF763).
    let moved: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| {
            ids.iter()
                .filter_map(|i| {
                    let s = *sides.get(*i)?;
                    if concave_open.contains(i) {
                        Some(s)
                    } else if open.contains(i) {
                        None
                    } else {
                        Some(s.moved(-t))
                    }
                })
                .collect()
        })
        .collect();
    // No cavity: the wall fills the body; left to the caller's refusal, as is a cavity or
    // difference whose Boolean refuses (the stop and the budget are passed on).
    let Some(Some(cavity)) = unproved(union_of(&moved, &bx, big, &mut report, cx))? else {
        return Ok(None);
    };
    let difference = boolean(outer.body, &cavity, BooleanOp::Subtract, cx).map_err(boolean_err);
    let Some(made) = unproved(difference)? else {
        return Ok(None);
    };
    report.extend(made.report);
    Ok(Some(Done::new(made.body, made.changes, report.kind())))
}

/// Every face of `body` offset inward by `d < 0` with [`crate::Join::Extend`], where `body`
/// is proved to be the intersection of its faces' sides (module docs: no concave join, a
/// sphere among the sides, as for [`by_terms`]): with every edge convex, the extended offset
/// is the intersection of the sides each moved by the wall into its material (PF1947). That
/// holds through any change of topology the moved faces make (the inset sides of a block in
/// a ball meeting again across the ball's band, #25013), where the face-by-face join
/// refuses; the pin's solid offset builds the same body by splitting the loop that crosses
/// itself (its `crossing_loops`, PF1948 for the general case). Decided up front from the
/// certificate, never after a refusal of the join.
///
/// `Ok(None)`, and the face-by-face join, only where the route is not taken: the reading is
/// not proved (a Boolean of the certificate that refuses leaves it unproved, as in
/// [`by_terms`]), the body has a concave join, or it is of one side (its own face moved).
/// Once the reading is proved the inset owns the answer: an empty intersection of the moved
/// sides is [`OffsetError::NoSolid`] (the pin's solid offset refuses there too, status
/// 1001), and any failure after the proof is an error, never a fall back to the join.
///
/// The faces' lineage is by the sides: an inset face is the [`Origin::Offset`] of every
/// face of `body` whose side, moved by the wall, it lies on.
///
/// # Errors
///
/// - [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the
///   certificate and the moved sides' Booleans;
/// - [`OffsetError::NoSolid`] when the moved sides hold nothing;
/// - [`OffsetError::Boolean`] when a Boolean of the moved sides refuses;
/// - [`OffsetError::Defect`]: a side's solid that does not build, an inset face on no
///   moved side or whose side does not read ([`OffsetDefect::Geometry`]: the box's own
///   face cannot stand in the inset, the box being wider than the body), or the inset not
///   written over the body's records (`crate::regions::transplant`).
pub(crate) fn inset(
    body: &Brep,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(Reading {
        sides,
        of_face,
        joins,
        bx,
        big,
        work,
        ..
    }) = read(body, &BTreeSet::new(), (d, Reach::Few), Samples::of, cx)?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(work);
    if joins != 0 || sides.len() < 2 {
        return Ok(None);
    }
    let moved: Vec<Side> = sides.iter().map(|s| s.moved(-d)).collect();
    let Some(made) = term(&moved, &bx, big, &mut report, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &of_face, &BTreeSet::new(), cx)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// `made`, bounded by the sides `moved`, written over `body`'s records: a face is the offset of
/// every face of `body` whose moved side it lies on (`of_face`), or that face itself where it
/// is one of `opened`, left where it is.
///
/// # Errors
///
/// [`OffsetError::Defect`]: a face on no moved side (it would be the box's) or whose side does
/// not read ([`OffsetDefect::Geometry`]), or the body not written (`crate::regions::transplant`).
fn derived(
    body: &Brep,
    made: &Brep,
    moved: &[Side],
    of_face: &BTreeMap<FaceId, usize>,
    opened: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<(Brep, scx_brep::Changes), OffsetError> {
    let tol = body.resolution().zone().mm();
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    for face in made.faces() {
        let on = side_of(face).ok_or_else(unmade)?;
        let from: Vec<Origin> = of_face
            .iter()
            .filter(|&(_, &i)| moved.get(i).is_some_and(|m| m.same(&on, tol)))
            .map(|(&f, _)| {
                if opened.contains(&f) {
                    Origin::Face(f)
                } else {
                    Origin::Offset(Entity::Face(f))
                }
            })
            .collect();
        if from.is_empty() {
            return Err(unmade());
        }
        origins.push((face.id(), from));
    }
    transplant(body, made, &origins, cx).map_err(OffsetError::Defect)
}

/// The cavity of the inward shell of `body` by the wall `d < 0`, open through the planes
/// `opened`, where `body` is proved to be the union of the kept terms of its faces' sides
/// (module docs): the same union with every closed side moved by the wall and the open ones
/// left where they are. For a caller that knows from the faces that the offset face by face
/// loses one (`crate::landing::rib_closes`), so no offset is tried first.
///
/// `Ok(None)` only where the reading is not proved, or an open face is not a plane. Once it is
/// proved the union owns the answer, as [`inset`]'s term does.
///
/// # Errors
///
/// As [`inset`], the Booleans' being those of the union.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let plane = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if !opened.iter().all(plane) {
        return Ok(None);
    }
    let Some(Reading {
        sides,
        of_face,
        open,
        kept,
        bx,
        big,
        work,
        ..
    }) = read(body, opened, (d, Reach::Few), Samples::of, cx)?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(work);
    let moved: Vec<Side> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| if open.contains(&i) { *s } else { s.moved(-d) })
        .collect();
    let terms: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| ids.iter().filter_map(|&i| moved.get(i).copied()).collect())
        .collect();
    let Some(made) = union_of(&terms, &bx, big, &mut report, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &of_face, opened, cx)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// `body` read as a union of terms of its faces' sides and certified (module docs), for
/// the inward wall `t < 0` with `opened` faces open; `None` when the reading is not proved.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the certificate's Booleans.
fn read(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    (t, reach): (f64, Reach),
    samples: fn(&Brep) -> Samples,
    cx: &mut Cx<'_>,
) -> Result<Option<Reading>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut sides: Vec<Side> = Vec::new();
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in body.faces() {
        let Some(s) = side_of(face) else {
            return Ok(None);
        };
        let i = sides
            .iter()
            .position(|q| q.same(&s, tol))
            .unwrap_or_else(|| {
                sides.push(s);
                sides.len() - 1
            });
        of_face.insert(face.id(), i);
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut budget = cx.budget();
    for edge in body.edges() {
        let e = edge.id();
        // A sphere's pole is a point of that one face, no join.
        if matches!(edge.shape(), EdgeShape::Collapsed) && on_sphere(body, edge.fins()) {
            continue;
        }
        let Some([fa, fb]) = body.edge_face_pair(e) else {
            return Ok(None);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(None);
        };
        if a == b {
            continue;
        }
        match convex_along(body, e, SMOOTH, &mut budget, cx.stop) {
            Ok(ConvexAlong::Concave) => {
                pairs.insert((a.min(b), a.max(b)));
            }
            Ok(ConvexAlong::Convex | ConvexAlong::Tangent) => {}
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Ok(None),
        }
    }
    let mut report = Report::<NoItems>::empty(budget.used());
    // (the certificate's reports, of which only the work is kept: [`Reading::work`])
    // With no concave join the body is one term, the overlap of its sides. The sphere gets
    // that reading (a hole right through a cut ball); every other such body is the offset's.
    let balls = sides.iter().any(|s| matches!(s, Side::Ball { .. }));
    if (pairs.is_empty() && !balls) || (reach == Reach::Few && pairs.len() > MAX_CONCAVE) {
        return Ok(None);
    }
    if !balls {
        sides.iter_mut().for_each(Side::unframe);
    }
    let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
    // A concave join whose moved faces part (two bosses' walls the wall pulls apart) has no
    // sharp wall: the cavities would stand apart with a fin between them that is thicker
    // than the wall, so the offset's change of topology stands (PF1700; the pin refuses it
    // too). Decided before any Boolean runs.
    // Read for more terms, faces that only touch have parted too: the cavities would meet in a line.
    let at = |i: usize| sides.get(i).map(|s| s.moved(-t));
    let touch = if reach == Reach::Few { tol } else { -tol };
    if pairs.iter().any(|&(a, b)| match (at(a), at(b)) {
        (Some(a), Some(b)) => parted(a, b, touch),
        _ => false,
    }) {
        return Ok(None);
    }
    // An open face's side must not be a closed face's too. In no concave pair it holds the whole
    // body. In one, it is read only for more terms, and only a plane: it stays where it is in the
    // terms that hold it, so each one's cavity ends in it and does not enter another's wall.
    let open: BTreeSet<usize> = opened
        .iter()
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let shared = of_face
        .iter()
        .any(|(f, i)| !opened.contains(f) && open.contains(i));
    if shared {
        return Ok(None);
    }
    let concave_open: BTreeSet<usize> = pairs
        .iter()
        .flat_map(|&(a, b)| [a, b])
        .filter(|i| open.contains(i))
        .collect();
    let plane = |i: &usize| matches!(sides.get(*i), Some(Side::Plane { .. }));
    let more = pairs.len() > MAX_CONCAVE || !concave_open.is_empty();
    if more != (reach == Reach::More) || !concave_open.iter().all(plane) {
        return Ok(None);
    }
    let drops = if pairs.len() <= MAX_CONCAVE {
        choices(&pairs)
    } else {
        match covers(&pairs, MAX_TERMS) {
            Some(least) => least.into_iter().collect(),
            None => return Ok(None),
        }
    };
    let samples = samples(body);
    let terms: Vec<(Vec<usize>, Vec<Side>)> = drops
        .iter()
        .map(|d| {
            sides
                .iter()
                .copied()
                .enumerate()
                .filter(|(i, _)| !d.contains(i))
                .unzip()
        })
        .filter(|(_, t): &(Vec<usize>, Vec<Side>)| !samples.leave(t))
        .collect();
    if !samples.covered(&terms) {
        return Ok(None);
    }
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let (lo, hi) = (bb.min(), bb.max());
    let diag = (hi - lo).length();
    let Some(bx) = bb.expanded(-t + 0.25 * diag) else {
        return Ok(None);
    };
    let big = 2.0 * (bx.max() - bx.min()).length();
    // The certificate: each kept term inside the body, and the kept terms cover it.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut cover: Option<Brep> = None;
    for (ids, list) in terms {
        let Some(solid) = unproved(term(&list, &bx, big, &mut report, cx))? else {
            return Ok(None);
        };
        let Some(solid) = solid else {
            continue;
        };
        let Some(out) = unproved(op(&solid, body, BooleanOp::Subtract, &mut report, cx))? else {
            return Ok(None);
        };
        if !empty(&out) {
            continue;
        }
        kept.push(ids);
        cover = Some(match cover {
            None => solid,
            Some(prev) => {
                let Some(u) = unproved(op(&prev, &solid, BooleanOp::Union, &mut report, cx))?
                else {
                    return Ok(None);
                };
                u
            }
        });
    }
    let Some(cover) = cover else {
        return Ok(None);
    };
    match unproved(op(body, &cover, BooleanOp::Subtract, &mut report, cx))? {
        Some(rest) if empty(&rest) => {}
        _ => return Ok(None),
    }
    Ok(Some(Reading {
        sides,
        of_face,
        open,
        concave_open,
        joins: pairs.len(),
        pairs,
        kept,
        bx,
        big,
        work: report.work,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Scratch};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::budget::{Budget, Stop};

    fn at(x: f64, y: f64, z: f64) -> Frame {
        frame_along(Point3::new(x, y, z), Vec3::new(0.0, 0.0, 1.0)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn vol(b: &Brep) -> f64 {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    /// A 20 x 20 x 10 block with a half ball of radius `r` on its top.
    fn domed(r: f64, cx: &mut Cx<'_>) -> Brep {
        let base = block(&at(0.0, 0.0, 0.0), [20.0, 20.0, 10.0].map(mm), cx);
        let dome = sphere(&at(10.0, 10.0, 10.0), mm(r), cx);
        boolean(
            &base.unwrap().body,
            &dome.unwrap().body,
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    }

    /// The wall at, past and short of the dome's radius: a ball the wall takes whole is an
    /// empty term, never a ball of the radius past zero. Short of it the dome keeps the ball
    /// that is left, above the box's cavity.
    #[test]
    fn a_ball_the_wall_takes_whole_is_empty() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let w = 1.0;
        for (r, left) in [
            (1.1, 0.1),
            (1.0 + 1e-9, 0.0),
            (1.0, 0.0),
            (1.0 - 1e-9, 0.0),
            (0.9, 0.0),
            (0.4, 0.0),
        ] {
            let body = domed(r, &mut cx);
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut cx)
                .unwrap()
                .unwrap_or_else(|| panic!("dome {r}: no reading"));
            let ball = 4.0 / 3.0 * PI * left * left * left;
            let want = 4000.0 + 2.0 / 3.0 * PI * r * r * r - 18.0 * 18.0 * 8.0 - ball;
            let got = vol(&made.body);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "dome {r}: {got} vs {want}"
            );
        }
    }

    /// Every term empty: no cavity, left to the caller's refusal.
    #[test]
    fn a_wall_that_fills_the_body_gives_nothing() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let body = domed(3.0, &mut cx);
        for w in [5.0, 10.0] {
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut cx).unwrap();
            assert!(made.is_none(), "wall {w}");
        }
    }

    /// The cover is proved by the Boolean, not by volume. A narrow hole ends in a wider ball
    /// `gap` above the block's bottom, so no term holds the column of material under the
    /// ball inside the hole's cylinder: 3e-9 of the body and less, and the reading is refused,
    /// by the points and, with no points to try, by the Boolean.
    #[test]
    fn a_sliver_no_term_covers_is_refused() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        for gap in [1e-2, 1e-3] {
            let base = domed(3.0, &mut cx);
            let hole = cylinder(&at(3.0, 3.0, 1.5), mm(0.02), mm(20.0), &mut cx);
            let ball = sphere(&at(3.0, 3.0, 1.0 + gap), mm(1.0), &mut cx);
            let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let through = cylinder(&at(3.0, 3.0, -1.0), mm(0.02), mm(20.0), &mut cx);
            let covered = cut(&base, &through.unwrap().body, &mut cx);
            let made =
                by_terms(&covered, &shut, Outer::own(&covered, &shut), -0.1, &mut cx).unwrap();
            assert!(made.is_some(), "the hole right through reads");
            let body = cut(&base, &hole.unwrap().body, &mut cx);
            let body = cut(&body, &ball.unwrap().body, &mut cx);
            assert!(Samples::of(&body).0.len() > 12);
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -0.1, &mut cx).unwrap();
            assert!(made.is_none(), "gap {gap}");
            let none = |_: &Brep| Samples(Vec::new());
            let made = sampled(
                &covered,
                &shut,
                Outer::own(&covered, &shut),
                (-0.1, Reach::Few),
                none,
                &mut cx,
            )
            .unwrap();
            assert!(
                made.is_some(),
                "the hole right through reads without points"
            );
            let made = sampled(
                &body,
                &shut,
                Outer::own(&body, &shut),
                (-0.1, Reach::Few),
                none,
                &mut cx,
            )
            .unwrap();
            assert!(made.is_none(), "gap {gap} without points");
        }
    }

    /// A ball of radius 10 cut by the plane `z = 3` (the intersection of its two sides),
    /// every face moved in by `w`: the ball of radius `10 - w` cut by `z = 3 - w`, whose
    /// volume is the ball's less its cap of height `h = r - c`, `pi h^2 (3 r - h) / 3`. Each
    /// inset face comes from the face whose moved side it lies on. A ball alone (one side)
    /// and the domed block (a concave join) are left to the face-by-face join.
    #[test]
    fn a_cut_ball_insets_to_its_moved_sides() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let cut_ball = |cx: &mut Cx<'_>| {
            let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), cx).unwrap().body;
            let slab = block(&at(-20.0, -20.0, -20.0), [40.0, 40.0, 23.0].map(mm), cx);
            boolean(&ball, &slab.unwrap().body, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        };
        let capped = |r: f64, c: f64| {
            let h = r - c;
            4.0 * PI * r * r * r / 3.0 - PI * h * h * (3.0 * r - h) / 3.0
        };
        let body = cut_ball(&mut cx);
        assert!((vol(&body) - capped(10.0, 3.0)).abs() <= 1e-9 * capped(10.0, 3.0));
        for w in [0.5, 2.0] {
            let made = inset(&body, -w, &mut cx).unwrap().unwrap();
            let want = capped(10.0 - w, 3.0 - w);
            assert!(
                (vol(&made.body) - want).abs() <= 1e-9 * want,
                "wall {w}: {} {want}",
                vol(&made.body)
            );
            assert_eq!(made.body.faces().len(), 2, "wall {w}");
            for f in made.body.faces() {
                let from = made.changes.faces.origins(f.id()).unwrap();
                let [Origin::Offset(Entity::Face(g))] = from.as_slice() else {
                    panic!("wall {w}: {from:?}");
                };
                let same = |a: &Surface, b: &Surface| {
                    core::mem::discriminant(a) == core::mem::discriminant(b)
                };
                assert!(same(body.face(*g).unwrap().surface(), f.surface()));
            }
        }
        let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), &mut cx).unwrap().body;
        assert!(inset(&ball, -1.0, &mut cx).unwrap().is_none());
        assert!(
            inset(&domed(3.0, &mut cx), -1.0, &mut cx)
                .unwrap()
                .is_none()
        );
    }

    /// A U section 10 wide and high, 2 thick, extruded by 5: one floor concave with both arms. Each
    /// arm is a term only where the floor's side and the other arm's are dropped together, which no
    /// least choice does; without those the reading, by terms or by pieces, is lost.
    #[test]
    fn a_u_section_is_read_by_its_arms() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let whole = block(&at(0.0, 0.0, 0.0), [10.0, 10.0, 5.0].map(mm), &mut cx).unwrap();
        let slot = block(&at(2.0, 2.0, -1.0), [6.0, 9.0, 7.0].map(mm), &mut cx).unwrap();
        let body = boolean(&whole.body, &slot.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let shut = BTreeSet::new();
        let read = read(&body, &shut, (-0.5, Reach::Few), Samples::of, &mut cx)
            .unwrap()
            .unwrap();
        assert_eq!((read.pairs.len(), read.kept.len()), (2, 3));
        assert_eq!(
            (
                choices(&read.pairs).len(),
                covers(&read.pairs, MAX_TERMS).unwrap().len()
            ),
            (4, 2)
        );
        assert!(plane_pieces(&body, &shut, -0.5, &mut cx).unwrap().is_some());
        let made = by_terms(&body, &shut, Outer::own(&body, &shut), -0.5, &mut cx)
            .unwrap()
            .unwrap();
        // the section less the U 1 thick inside it, 4 long
        let want = (100.0 - 48.0) * 5.0 - (9.0 * 9.0 - 7.0 * 8.0) * 4.0;
        assert!(
            (vol(&made.body) - want).abs() < 1e-9 * want,
            "{}",
            vol(&made.body)
        );
        // and only a body it does not read is read for more
        let more = by_more_terms(&body, &shut, Outer::own(&body, &shut), -0.5, &mut cx);
        assert!(more.unwrap().is_none());
    }

    #[test]
    fn minimal_vertex_covers_collapse_bipartite_and_respect_limit() {
        // Empty graph -> single empty cover.
        assert_eq!(covers(&[], MAX_TERMS), Some(vec![BTreeSet::new()]));
        // Single edge -> two singleton covers.
        let one = covers(&[(0, 1)], MAX_TERMS).unwrap();
        assert_eq!(one.len(), 2);
        assert!(one.contains(&BTreeSet::from([0])));
        assert!(one.contains(&BTreeSet::from([1])));
        // Two joined bars: 7 concave pairs across {0,2,4} and {1,3,5}.
        let two_bars = [(0, 1), (2, 3), (4, 5), (0, 5), (1, 4), (0, 3), (1, 2)];
        let got = covers(&two_bars, MAX_TERMS).unwrap();
        assert!(got.contains(&BTreeSet::from([0, 2, 4])));
        assert!(got.contains(&BTreeSet::from([1, 3, 5])));
        for c in &got {
            assert!(
                two_bars
                    .iter()
                    .all(|&(a, b)| c.contains(&a) || c.contains(&b))
            );
            for &x in c {
                let mut smaller = c.clone();
                smaller.remove(&x);
                assert!(
                    two_bars
                        .iter()
                        .any(|&(a, b)| !smaller.contains(&a) && !smaller.contains(&b)),
                    "non-minimal cover {c:?}"
                );
            }
        }
        // Exceeding limit returns None.
        let five_disjoint = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)];
        assert!(covers(&five_disjoint, MAX_TERMS).is_none());
        // So does running out of steps, however many covers are allowed.
        let many: Vec<(usize, usize)> = (0..20).map(|i| (2 * i, 2 * i + 1)).collect();
        assert!(covers(&many, usize::MAX).is_none());
    }
}
