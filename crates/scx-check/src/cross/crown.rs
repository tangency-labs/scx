// Written for solidcorex. Apache-2.0.
//! Two rounds whose crowns lie in one plane, asked beside the crossing of their rails (#3604).
//!
//! A round of a disc's rim and a round of a bore's rim, both in the disc's top, are two tori with
//! parallel axes, their crowns (the circles they leave the top on, the rails) in one plane. Where
//! the rails cross both normals are the top's, so no angle is proved between the tori there
//! (module doc of [`super`], "Narrow asks across a crossing"), and they lie within the allowance of
//! each other for some microns to every side. A rim of one face that runs over the other there was scored
//! as inside it, as if the two were one surface. It bounds a wedge that opens with the square of the
//! distance from the crossing.
//!
//! **What the tori share.** At a drop `h` below the plane a torus of radii `R`, `r` is at the
//! distances `R + g` and `R - g` from its axis, `g = sqrt(h (2 r - h))`. With `s = sqrt h`,
//! `g(s) = s sqrt(2 r - s^2)`, so with `a = R_a ± g_a(s)` and `b = R_b ± g_b(s)` the common points
//! at that drop are the two crossings of two circles, their centres `d` apart:
//! `x = (d^2 + a^2 - b^2) / 2 d`, `y = ± sqrt(a^2 - x^2)`. Those eight curves of `s` are all the
//! common points at that drop. `g` grows with `s`, so past both rails there is one, and
//! the height between the tori has one sign on each side of it.
//!
//! **Read as chords.** For `s^2 <= r / 4`: `|g'| <= sqrt(2 r)` and `|g''| = 3 s / q + s^3 / q^3 < 1.2`,
//! `q = sqrt(2 r - s^2)`. These bound the second derivatives of `x` and of `y` (`y` away from 0), and a
//! chord over a step `t` of `s` is within `t^2 / 8` times that of the curve.
//!
//! **Two planes.** The stored crowns may be up to `e` apart, either one the lower, and the axes may
//! lean by rounding. No common point is over the lower crown: the true curves start there, not where
//! the nominal ones do, and beside a crown a drop of `e` is a width of `sqrt(2 r e)`. So a nominal
//! point at `s` is compared with true ones no higher than the lower crown, both ways:
//! - *From a common point.* Its drops below the two crowns differ by at most `e`. With `s^2` the lesser,
//!   which is not negative, one ring is read at `s` and the other at up to `sqrt(s^2 + e)`.
//! - *To a common point.* On the first torus's circle at the drop `s^2 + e` the drop below the second's
//!   crown is from `s^2` to `s^2 + 2 e`, so both have a ring there. Along that circle the second's
//!   distance less its ring's changes sign within the bound below: there is a common point, at the start too.
//!
//! Each ring is therefore read at most `l = sqrt(s^2 + 2 e) - s` past `s`, which moves its `g` by at most
//! `sqrt(2 r) l`, and the lean moves its distance by at most `e`. The crossing of the two circles
//! moves by `a b / (d y)` times a change of `a` or of `b`: `dx = a / d`, `dy = a (d - x) / (d y)` for the one,
//! `dx = -b / d`, `dy = b x / (d y)` for the other, with `(d - x)^2 + y^2 = b^2` and `x^2 + y^2 = a^2`. A chord claims that, `2 e` of height, its sag and the rounding of its ends. `l` falls
//! as `s` grows, so its value at the chord's start counts.
//!
//! **The rule** ([`Crowns::read`]). The shared piece an ask found on two such tori is a wedge, and no
//! boundary is scored for it, where
//! 1. every chord in the images of both the ask's boxes, widened as the stretches of a boundary scored for
//!    the piece are, scores within the allowance, as any
//!    crossing curve of the pair is scored: no common point there is deeper than that in both faces; and
//! 2. every edge the faces share there is within the allowance of the curve that
//!    leaves the rails on its side of them, and there is one there or by another such piece of the pair. A face's own
//!    seam that the other face ends on is left out: it is no cut of the two. An edge that leaves the
//!    curve is a cut in the wrong place, and the boundaries are scored as before.
//!
//! That is asked as low as the ask's shared pieces reach. A drop is a matter of the tube's angle alone, so the
//! lowest point of a piece is at one of its corners. Lower down the ask names the curves themselves, and
//! they are scored as before.
//!
//! Anything not proved is scored as before, so a crossing deeper than the allowance is found as it was.

use scx_brep::{Brep, Edge, Face, FaceId, Fin};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::SharedRegion;
use scx_surface::{Surface, Torus};

use super::{Bound, Halt, Item, Outcome, Pair, boxed, claim_of, spend};
use crate::error::CheckError;

/// The most chords a curve is read in: a bound on the work. A curve that needs more is not read.
const CHORDS: usize = 64;

/// The most pieces the shared edges are cut into: a bound on the work. Edges that need more are not
/// proved along the curve.
const PIECES: usize = 512;

/// What a bound worked out in a few products and roots is raised by, for their rounding.
const UP: f64 = 1.0 + 1e-9;

/// The curves two such tori share in an ask's images.
pub(super) struct Crowns {
    chords: Vec<Chord>,
    images: [Extent3d; 2],
    /// How far past them the edges are read.
    margin: f64,
    slab: Slab,
    /// Each torus's centre and major radius.
    rings: [(Point3, f64); 2],
    up: Vec3,
}

/// The points no more than `drop` below the plane of the crowns, a point `at` of which is given.
struct Slab {
    up: Vec3,
    at: Point3,
    drop: f64,
}

impl Slab {
    /// The least and the most a point of `bx` is below the crowns.
    fn drops(&self, bx: &[Ivl; 3]) -> [f64; 2] {
        let o = [self.at.x, self.at.y, self.at.z];
        let up = [self.up.x, self.up.y, self.up.z];
        let mut out = [0.0; 2];
        for ((c, i), o) in up.iter().zip(bx).zip(o) {
            let (p, q) = (c * (i.lo - o), c * (i.hi - o));
            out[0] -= p.max(q);
            out[1] -= p.min(q);
        }
        out
    }
}

/// What is proved of an ask's shared piece.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Reading {
    /// It is a wedge: the faces share the edge it opens from there.
    Wedge,
    /// No common point there is deep in both faces, and they share no edge there.
    Clear,
    /// Nothing.
    Open,
}

/// A chord of one of the curves.
struct Chord {
    line: Curve,
    /// How far the curve's points may be from it, and its points from the curve.
    off: f64,
    /// Which side of each rail the curve leaves them on: 1 outside the ring's major radius, -1 within.
    sides: [f64; 2],
}

/// A torus as the ring of one of its crowns.
struct Ring {
    major: f64,
    minor: f64,
}

/// `(R + g)`'s share of a ring at `s`, and its bound over `[0, s]`.
fn half_width(r: f64, s: f64) -> f64 {
    s * (2.0 * r - s * s).max(0.0).sqrt()
}

impl Crowns {
    /// Of the surfaces `on`, asked over boxes with these `images`, as low as the pieces `shared` the ask
    /// found on them; `None` where they are not two tori
    /// with one crown plane, or the images reach too low or too near the line of their centres for the
    /// bounds above.
    // perf: up to eight times `CHORDS` chords, a unit each, only for an ask that names a shared piece
    // of two tori whose crowns are in one plane.
    pub(super) fn of(
        on: [&Surface; 2],
        images: [Option<Extent3d>; 2],
        shared: &[SharedRegion],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halt> {
        let ([Surface::Torus(a), Surface::Torus(b)], [Some(ia), Some(ib)]) = (on, images) else {
            return Ok(None);
        };
        let images = [ia, ib];
        // As far past the images as a boundary near the shared piece is scored.
        let margin = 2.0 * allowed;
        let Some((ring, up, reach, apart)) = crowns(a, b, &images) else {
            return Ok(None);
        };
        let [ra, rb] = &ring;
        let least = ra.minor.min(rb.minor);
        let (oa, ob) = (a.frame().origin(), b.frame().origin());
        // Below the shared piece the ask's own curves are read: this is asked a little past it.
        let drop = 4.0 * reach.min(deepest(on, shared, oa + up * ra.minor, up, budget, stop)?);
        // The rings are read up to this much lower than a chord's point.
        let under = 2.0 * apart;
        if drop.is_nan() || drop < 0.0 || drop + under > 0.25 * least {
            return Ok(None);
        }
        let most = drop.sqrt() * UP;
        let lowest = (drop + under).sqrt() * UP;
        let between = ob - oa;
        let flat = between - up * between.dot(up);
        let d = flat.length();
        let size = [oa, ob]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(ra.major + rb.major + ra.minor + rb.minor, |m, c| {
                m.max(c.abs())
            });
        let round = 64.0 * f64::EPSILON * size;
        if d <= 1e3 * round {
            return Ok(None);
        }
        let (ex, ey) = (flat / d, up.cross(flat / d));
        // How far a length of the two circles may be off beside their drops.
        let loose = round + apart;
        // The bounds over `[0, lowest]` (module doc, "Read as chords").
        let (ga, gb) = (
            half_width(ra.minor, lowest) * UP + loose,
            half_width(rb.minor, lowest) * UP + loose,
        );
        let (wide_a, wide_b) = (ra.major + ga, rb.major + gb);
        let x_0 = (d * d + ra.major * ra.major - rb.major * rb.major) / (2.0 * d);
        let x_most = (x_0.abs() + (wide_a * ga + wide_b * gb) / d) * UP
            + loose * (1.0 + (wide_a + wide_b) / d);
        let low = ra.major - ga;
        let y_least = ((low * low) / UP - x_most * x_most).max(0.0).sqrt() / UP;
        if low <= 0.0 || rb.major <= gb || y_least <= round {
            return Ok(None);
        }
        let (a_1, b_1) = ((2.0 * ra.minor).sqrt(), (2.0 * rb.minor).sqrt());
        let x_1 = (wide_a * a_1 + wide_b * b_1) / d;
        let x_2 = (a_1 * a_1 + b_1 * b_1 + 1.2 * (wide_a + wide_b)) / d;
        let y_1 = (wide_a * a_1 + x_most * x_1) / y_least;
        let y_2 = (a_1 * a_1 + 1.2 * wide_a + x_1 * x_1 + x_most * x_2 + y_1 * y_1) / y_least;
        let bend = (x_2 * x_2 + y_2 * y_2 + 4.0).sqrt() * UP;
        let count = (most * (bend * 8.0 / allowed).sqrt()).ceil().max(1.0);
        if count > CHORDS as f64 {
            return Ok(None);
        }
        let step = most / count;
        let sag = step * step * bend / 8.0 * UP;
        // How far the crossing moves for a change of `a` or of `b` (module doc, "Two planes"), and of any
        // of its lengths.
        let by_width = wide_a * wide_b / (d * y_least) * UP;
        let by_any = ((wide_a + wide_b + x_most) / d + 1.0) * (1.0 + x_most / y_least) * UP;
        let by_lift = by_width * (a_1 + b_1);
        let at = |s: f64, [i, j, k]: [f64; 3]| {
            let (p, q) = (
                ra.major + i * half_width(ra.minor, s),
                rb.major + j * half_width(rb.minor, s),
            );
            let x = (d * d + p * p - q * q) / (2.0 * d);
            let y = k * (p * p - x * x).max(0.0).sqrt();
            oa + ex * x + ey * y + up * (ra.minor - s * s)
        };
        let mut chords = Vec::new();
        for i in [1.0, -1.0] {
            for j in [1.0, -1.0] {
                for k in [1.0, -1.0] {
                    for n in 0..count as usize {
                        spend(budget, stop)?;
                        let s = step * n as f64;
                        // `sqrt(s^2 + under) - s`
                        let lift = under / ((s * s + under).sqrt() + s);
                        let off = (sag + by_lift * lift + by_any * loose + under) * UP;
                        // It proves nothing of a point the allowance away.
                        if claim_of(Length::from_mm(off)) > allowed {
                            return Ok(None);
                        }
                        let (p, q) = (at(s, [i, j, k]), at(s + step, [i, j, k]));
                        let meets = |x: &Extent3d| beside(&spanned(p, q), x, off + margin);
                        if images.iter().all(meets)
                            && let Ok(line) = Line::through(p, q)
                        {
                            chords.push(Chord {
                                line: Curve::Line(line),
                                off,
                                sides: [i, j],
                            });
                        }
                    }
                }
            }
        }
        Ok(Some(Self {
            chords,
            images,
            margin,
            slab: Slab {
                up,
                at: oa + up * ra.minor,
                drop,
            },
            rings: [(oa, ra.major), (ob, rb.major)],
            up,
        }))
    }

    /// What the shared piece the ask found is (module doc, "The rule"). `shared` are the
    /// bounds of the edges both faces have.
    pub(super) fn read(
        &self,
        pair: &Pair<'_>,
        shared: &[&Bound<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, CheckError> {
        let faces = pair.faces.map(Face::id);
        let proved = match self.along(pair.body, faces, shared, pair.allowed, budget, stop) {
            Ok(Reading::Open) | Err(Halt::Exhausted | Halt::Enclosure) => return Ok(Reading::Open),
            Ok(proved) => proved,
            Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
        };
        let items: Vec<Item<'_>> = (self.chords.iter())
            .map(|c| Item {
                claim: claim_of(Length::from_mm(c.off)),
                ..Item::on(&c.line, 0.0, 1.0)
            })
            .collect();
        Ok(match pair.verdict(&items, false, budget, stop)? {
            Outcome::Clean => proved,
            Outcome::Over { .. } | Outcome::Open { .. } => Reading::Open,
        })
    }

    /// How far outside each ring's major radius `p` is.
    fn past(&self, p: Point3) -> [f64; 2] {
        self.rings.map(|(at, major)| {
            let from = p - at;
            (from - self.up * from.dot(self.up)).length() - major
        })
    }

    /// Whether every edge of `shared` that is no seam of either face keeps within `allowed` of the
    /// chords in both images, and there is one there; `Open` where one does not.
    fn along(
        &self,
        body: &Brep,
        faces: [FaceId; 2],
        shared: &[&Bound<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, Halt> {
        let mut found = Reading::Clear;
        let mut pieces = 0;
        for bound in shared {
            spend(budget, stop)?;
            let fins = body.edge(bound.edge).into_iter().flat_map(Edge::fins);
            if a_seam(fins, faces, budget, stop)? {
                continue;
            }
            // A round is one side of its rail, so the edge is in one quarter: its middle's.
            let sides = (self.past(bound.curve.point(bound.over.mid()))).map(f64::signum);
            let mut left = vec![(bound.over.min(), bound.over.max())];
            while let Some((lo, hi)) = left.pop() {
                spend(budget, stop)?;
                let bx = boxed(bound.curve.enclose_over(lo, hi));
                let within = |b: &[Ivl; 3]| {
                    self.images.iter().all(|x| beside(b, x, self.margin))
                        && self.slab.drops(b)[0] <= self.slab.drop
                };
                if !within(&bx) {
                    continue;
                }
                pieces += 1;
                if pieces > PIECES {
                    return Ok(Reading::Open);
                }
                let mid = 0.5 * (lo + hi);
                let p = bound.curve.point(mid);
                let far = reach_of(&bx, p);
                let mut near = f64::INFINITY;
                for chord in &self.chords {
                    spend(budget, stop)?;
                    if chord.sides == sides
                        && let Curve::Line(line) = &chord.line
                    {
                        near = near.min(to_chord(p, line) + chord.off);
                    }
                }
                if near + far <= allowed {
                    found = Reading::Wedge;
                } else if (near - far > allowed && within(&spanned(p, p)))
                    || !(lo < mid && mid < hi)
                {
                    return Ok(Reading::Open);
                } else {
                    left.extend([(lo, mid), (mid, hi)]);
                }
            }
        }
        Ok(found)
    }
}

/// The two tori as rings, the way up, how far below the first one's crown plane both images may reach,
/// and how far the second torus may be, up or across, from one whose axis is parallel to the first's
/// and whose crown is in that plane. Of the planes above and below, the one the images are nearer.
fn crowns(a: &Torus, b: &Torus, images: &[Extent3d; 2]) -> Option<([Ring; 2], Vec3, f64, f64)> {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let ring = |t: &Torus| Ring {
        major: t.major().mm(),
        minor: t.minor().mm(),
    };
    let (ra, rb) = (ring(a), ring(b));
    let between = ob - oa;
    // Read from one origin to the other: the rounding is of the parts' own size, wherever they are.
    let own = 8.0 * f64::EPSILON * (between.length() + ra.minor + rb.minor);
    // An angle is at most pi / 2 times its sine, and turns a point by that times its distance: the larger
    // torus's, so that neither order of the two is told more.
    let tipped = if za == zb || za == -zb {
        0.0
    } else {
        let arm = (ra.major + ra.minor).max(rb.major + rb.minor);
        1.6 * (za.cross(zb).length() + 4.0 * f64::EPSILON) * arm
    };
    let (up, apart, reach) = [za, -za]
        .into_iter()
        .map(|up| {
            let apart = (between.dot(up) + rb.minor - ra.minor).abs() + tipped + own;
            let drop = |x: &Extent3d| {
                let (lo, hi) = (x.min() - oa, x.max() - oa);
                let least = |c: f64, l: f64, h: f64| (c * l).min(c * h);
                ra.minor
                    - least(up.x, lo.x, hi.x)
                    - least(up.y, lo.y, hi.y)
                    - least(up.z, lo.z, hi.z)
            };
            let [p, q] = images.each_ref().map(drop);
            // Off the images' own rounding too.
            let far = [oa.x, oa.y, oa.z]
                .iter()
                .fold(0.0_f64, |m, c| m.max(c.abs()));
            let reach = p.min(q).max(0.0) + apart + 8.0 * f64::EPSILON * far;
            (up, apart, reach)
        })
        .min_by(|x, y| (x.1 + x.2).total_cmp(&(y.1 + y.2)))?;
    Some(([ra, rb], up, reach, apart))
}

/// How far below the plane of the crowns, a point `at` of it given, the pieces `shared` go: the most of
/// their corners on both surfaces, infinite where one is not bounded. A unit a corner.
fn deepest(
    on: [&Surface; 2],
    shared: &[SharedRegion],
    at: Point3,
    up: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halt> {
    let mut low = 0.0_f64;
    for piece in shared {
        let SharedRegion::Polygon(o) = piece else {
            return Ok(f64::INFINITY);
        };
        for (surface, corners) in on.iter().zip([&o.on_a, &o.on_b]) {
            for &q in corners {
                spend(budget, stop)?;
                low = low.max(-(surface.point(q) - at).dot(up));
            }
        }
    }
    Ok(low)
}

/// Whether the edge with the uses `fins` is a seam of one of `faces`: two of them are that face's. A
/// unit a use read.
fn a_seam(
    fins: impl Iterator<Item = Fin>,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let mut uses = [0_u8; 2];
    for fin in fins {
        spend(budget, stop)?;
        for (n, f) in uses.iter_mut().zip(faces) {
            if fin.face == f {
                *n += 1;
                if *n == 2 {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The box of two points.
fn spanned(p: Point3, q: Point3) -> [Ivl; 3] {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| Ivl::new(a.min(b), a.max(b)))
}

/// Whether the box `bx`, grown by `by`, meets `x`.
fn beside(bx: &[Ivl; 3], x: &Extent3d, by: f64) -> bool {
    let (lo, hi) = (x.min(), x.max());
    let ends = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)];
    bx.iter()
        .zip(ends)
        .all(|(i, (l, h))| i.lo - by <= h && l <= i.hi + by)
}

/// The farthest a point of the box is from `p`.
fn reach_of(bx: &[Ivl; 3], p: Point3) -> f64 {
    let far = |i: &Ivl, c: f64| (i.hi - c).abs().max((c - i.lo).abs());
    let [x, y, z] = bx;
    Vec3::new(far(x, p.x), far(y, p.y), far(z, p.z)).length() * UP
}

/// The distance from `p` to the chord.
fn to_chord(p: Point3, line: &Line) -> f64 {
    let (from, way) = (p - line.origin(), line.direction());
    let t = (from.dot(way) / way.dot(way)).clamp(0.0, 1.0);
    (from - way * t).length() * UP
}

#[cfg(test)]
mod tests {
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;

    use super::*;

    /// The rounds of 0.5 on a disc of 15 and on a bore of 5 at 9.4, `lift` between their crowns; the second's
    /// axis up or down.
    fn rounds(lift: f64, up: bool) -> [Surface; 2] {
        let ring = |x: f64, z: f64, major: f64, up: bool| {
            let axis = if up { Vec3::Z } else { -Vec3::Z };
            let frame = Frame::new(Point3::new(x, 0.0, z), axis, Vec3::X).unwrap();
            let [major, minor] = [major, 0.5].map(Length::from_mm);
            Surface::Torus(Torus::new(frame, major, minor, Sense::Forward).unwrap())
        };
        [ring(0.0, 4.5, 14.5, true), ring(9.4, 4.5 + lift, 5.5, up)]
    }

    /// Where the rails cross: `x = (9.4^2 + 14.5^2 - 5.5^2) / 18.8`.
    fn crossing() -> Point3 {
        let x = 268.36 / 18.8;
        Point3::new(x, (14.5_f64 * 14.5 - x * x).sqrt(), 5.0)
    }

    /// A box about it, `drop` deep.
    fn about(drop: f64) -> [Option<Extent3d>; 2] {
        let p = crossing();
        let half = 1e-4;
        [Extent3d::from_bounds(
            p.x - half,
            p.y - half,
            p.z - drop,
            p.x + half,
            p.y + half,
            p.z,
        ); 2]
    }

    fn read(on: &[Surface; 2], budget: &mut Budget, stop: &Stop) -> Result<Option<Crowns>, Halt> {
        Crowns::of([&on[0], &on[1]], about(1e-8), &[], 1e-5, budget, stop)
    }

    /// How far `p` is off a torus about z.
    fn off(p: Point3, x: f64, major: f64) -> f64 {
        let out = Point2::new(p.x - x, p.y).distance(Point2::ORIGIN) - major;
        (Point2::new(out, p.z - 4.5).distance(Point2::ORIGIN) - 0.5).abs()
    }

    #[test]
    fn the_chords_are_on_both_rounds_and_leave_the_crossing_in_each_quarter() {
        for up in [true, false] {
            let on = rounds(0.0, up);
            let whole = [SharedRegion::InBothFaces(Vec::new())];
            let got = Crowns::of(
                [&on[0], &on[1]],
                about(1e-8),
                &whole,
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            for chord in &got.chords {
                for t in [0.0, 0.5, 1.0] {
                    let p = chord.line.point(t);
                    let far = off(p, 0.0, 14.5).max(off(p, 9.4, 5.5));
                    assert!(far <= chord.off + 1e-14, "{far:e} past {:e}", chord.off);
                }
            }
            for sides in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                let starts = got
                    .chords
                    .iter()
                    .any(|c| c.sides == sides && c.line.point(0.0).distance(crossing()) < 1e-12);
                assert!(starts, "{sides:?}");
            }
        }
    }

    /// The reviewed pair: tubes of 10 and 0.01 on rings of 20 and 10, `sqrt(300)` apart, the second's crown
    /// `lift` over the first's.
    fn unequal(lift: f64, up: bool) -> [Surface; 2] {
        let ring = |x: f64, z: f64, major: f64, minor: f64, axis: Vec3| {
            let frame = Frame::new(Point3::new(x, 0.0, z), axis, Vec3::X).unwrap();
            let [major, minor] = [major, minor].map(Length::from_mm);
            Surface::Torus(Torus::new(frame, major, minor, Sense::Forward).unwrap())
        };
        let axis = if up { Vec3::Z } else { -Vec3::Z };
        [
            ring(0.0, 0.0, 20.0, 10.0, Vec3::Z),
            ring(APART, 9.99 + lift, 10.0, 0.01, axis),
        ]
    }

    /// `sqrt(300)`.
    const APART: f64 = 17.320_508_075_688_775;

    /// The point both such tori have in the quarter `sides`, at the drop `s^2` below the lower crown:
    /// each ring is read at its own drop.
    fn common(on: &[Surface; 2], sides: [f64; 2], y_side: f64, s: f64) -> Point3 {
        let [a, b] = on.each_ref().map(|t| match t {
            Surface::Torus(t) => (t.frame().origin(), t.major().mm(), t.minor().mm()),
            _ => panic!("two tori"),
        });
        // Differences of numbers within twice each other: exact.
        let below = (10.0 - b.0.z) - b.2;
        let h = s * s;
        let (ha, hb) = (h + below.max(0.0), h + (-below).max(0.0));
        let wide = |r: f64, h: f64| (h * (2.0 * r - h)).sqrt();
        let (p, q) = (
            a.1 + sides[0] * wide(a.2, ha),
            b.1 + sides[1] * wide(b.2, hb),
        );
        let d = b.0.x;
        let x = (d * d + p * p - q * q) / (2.0 * d);
        let at = Point3::new(x, y_side * (p * p - x * x).sqrt(), 10.0 - ha);
        for (t, w, h) in [(a, p, ha), (b, q, hb)] {
            let out = Point2::new(at.x - t.0.x, at.y).distance(Point2::ORIGIN);
            assert!((out - w).abs() < 1e-13, "off its ring");
            // On the tube: `w` from the crown at the drop `h`.
            let g = w - t.1;
            assert!((g * g - h * (2.0 * t.2 - h)).abs() < 1e-13);
        }
        at
    }

    /// The least of `far` over `[lo, hi]`, on a grid and on finer ones about its best.
    fn least(mut lo: f64, mut hi: f64, far: impl Fn(f64) -> f64) -> f64 {
        let (first, last) = (lo, hi);
        let mut best = f64::INFINITY;
        for _ in 0..5 {
            let step = (hi - lo) / 200.0;
            let (mut at, mut got) = (lo, f64::INFINITY);
            for n in 0..=200 {
                let s = lo + step * f64::from(n);
                if far(s) < got {
                    (at, got) = (s, far(s));
                }
            }
            best = best.min(got);
            (lo, hi) = ((at - step).max(first), (at + step).min(last));
        }
        best
    }

    /// Two crowns a hair apart, either the lower, the wider tube first and last: every chord's points are as
    /// near a point both tori have as it claims, and every such point in the box as near a chord. The
    /// lower crown is where they start: with it 2e-11 down, no common point is nearer than 2e-5 to the place the
    /// rails would cross at in one plane, so the chords prove nothing at 1e-5 and none is given.
    #[test]
    fn chords_of_unequal_tubes_are_as_near_the_true_curve_as_they_claim() {
        let start = Point3::new(APART, 10.0, 10.0);
        let half = 1e-4;
        let images = [Extent3d::from_bounds(
            start.x - half,
            start.y - half,
            start.z - 1e-9,
            start.x + half,
            start.y + half,
            start.z,
        ); 2];
        let whole = [SharedRegion::InBothFaces(Vec::new())];
        for size in [0.0, 1e-14, 5e-14, 1e-13, 5e-13, 2e-11, 1e-10] {
            for (lift, up, swap) in [
                (size, true, false),
                (size, true, true),
                (-size, true, false),
                (-size, true, true),
                (size, false, false),
                (-size, false, true),
            ] {
                let on = unequal(lift, up);
                let order = if swap {
                    [&on[1], &on[0]]
                } else {
                    [&on[0], &on[1]]
                };
                let case = format!("{lift:e}, up {up}, swap {swap}");
                let got = Crowns::of(
                    order,
                    images,
                    &whole,
                    1e-5,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let nearest = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]]
                    .map(|q| least(0.0, 1e-4, |s| common(&on, q, 1.0, s).distance(start)))
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                if size >= 2e-11 {
                    // `20 h` is the least square of the way to a ring's point at the drop `h` of the wider tube;
                    // under the narrower one's crown the wider is the lower at `lift > 0`, by 0.02 h.
                    assert!(lift > 0.0 || nearest > 1.9e-5, "{case}: {nearest:e}");
                    assert!(got.is_none(), "{case}");
                    continue;
                }
                // Between them the claims may be past the allowance.
                let Some(got) = got else {
                    assert!(size > 1e-13, "{case}: not read");
                    continue;
                };
                assert!(!got.chords.is_empty(), "{case}");
                for chord in &got.chords {
                    let sides = if swap {
                        [chord.sides[1], chord.sides[0]]
                    } else {
                        chord.sides
                    };
                    for t in [0.0, 0.1, 0.5, 1.0] {
                        let p = chord.line.point(t);
                        let far = least(0.0, 2e-4, |s| {
                            common(&on, sides, p.y.signum(), s).distance(p)
                        });
                        assert!(far <= chord.off, "{case}: {far:e} past {:e}", chord.off);
                    }
                }
                for quarter in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                    for n in 0..=40 {
                        // down to 1e-9 below the first crown, the box's own depth
                        let p = common(&on, quarter, 1.0, 3e-5 * f64::from(n) / 40.0);
                        let within = (p - start).length() < half;
                        let kept = got.chords.iter().any(|c| match &c.line {
                            Curve::Line(l) => {
                                let of = if swap {
                                    [c.sides[1], c.sides[0]]
                                } else {
                                    c.sides
                                };
                                of == quarter && to_chord(p, l) <= c.off
                            }
                            _ => false,
                        });
                        assert!(
                            kept || !within,
                            "{case}, {quarter:?}: {p:?} is off all chords"
                        );
                    }
                }
            }
        }
    }

    /// Crowns 1e-3 apart: the claims are past the allowance.
    #[test]
    fn crowns_of_two_planes_are_not_read() {
        let on = rounds(1e-3, true);
        assert!(matches!(
            read(&on, &mut Budget::unlimited(), &Stop::new()),
            Ok(None)
        ));
    }

    /// What it takes is granted, one unit less is refused as such, and a set stop is one before any work.
    #[test]
    fn the_chords_are_paid_for_and_stop() {
        let on = rounds(0.0, true);
        let mut all = Budget::unlimited();
        assert!(matches!(read(&on, &mut all, &Stop::new()), Ok(Some(_))));
        let units = all.used();
        assert!(units > 0);
        assert!(matches!(
            read(&on, &mut Budget::new(units), &Stop::new()),
            Ok(Some(_))
        ));
        for less in 0..units {
            assert!(matches!(
                read(&on, &mut Budget::new(less), &Stop::new()),
                Err(Halt::Exhausted)
            ));
        }
        let stop = Stop::new();
        stop.set();
        let mut none = Budget::unlimited();
        assert!(matches!(read(&on, &mut none, &stop), Err(Halt::Cancelled)));
        assert_eq!(none.used(), 0);
    }

    /// An edge of many uses, none a second one of either face: a unit each, at the exact grant, and a stop
    /// set on the way ends it there.
    #[test]
    fn a_seam_is_looked_for_at_a_unit_a_use() {
        let faces = [1, 2].map(FaceId::from_raw);
        let look = |fins: &[Fin], budget: &mut Budget| {
            a_seam(fins.iter().copied(), faces, budget, &Stop::new())
        };
        for n in [100, 400] {
            let mut fins: Vec<Fin> = (0..n)
                .map(|k| Fin::new(FaceId::from_raw(k + 1), Sense::Forward))
                .collect();
            let units = u64::from(n);
            let mut all = Budget::unlimited();
            assert!(matches!(look(&fins, &mut all), Ok(false)));
            assert_eq!(all.used(), units);
            assert!(matches!(look(&fins, &mut Budget::new(units)), Ok(false)));
            let less = &mut Budget::new(units - 1);
            assert!(matches!(look(&fins, less), Err(Halt::Exhausted)));
            // The second face's other use, first and last.
            fins.push(Fin::new(faces[1], Sense::Reversed));
            assert!(matches!(look(&fins, &mut Budget::unlimited()), Ok(true)));
            fins.reverse();
            assert!(matches!(look(&fins, &mut Budget::unlimited()), Ok(true)));

            let (stop, mut some) = (Stop::new(), Budget::unlimited());
            let on_the_way = fins.iter().copied().enumerate().map(|(k, fin)| {
                if k == 50 {
                    stop.set();
                }
                fin
            });
            // Off the seam's own faces, so that nothing but the stop ends it.
            let none = [n + 7, n + 8].map(FaceId::from_raw);
            let got = a_seam(on_the_way, none, &mut some, &stop);
            assert!(matches!(got, Err(Halt::Cancelled)));
            assert_eq!(some.used(), 50);
        }
    }

    /// Shared edges that are all seams are paid for, each and its uses, and stop before the first.
    #[test]
    fn shared_edges_that_are_all_left_out_are_paid_for() {
        let on = rounds(0.0, true);
        let crowns = read(&on, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let doc = scx_brep::Document::default();
        let [r, h] = [5.0, 3.0].map(Length::from_mm);
        let body = scx_testkit::bodies::made::cylinder(&Frame::WORLD, r, h, &doc)
            .unwrap()
            .body;
        let seam = body
            .edges()
            .find(|e| {
                let mut faces = e.fins().map(|f| f.face);
                faces.next() == faces.next()
            })
            .unwrap();
        let wall = seam.fins().next().unwrap().face;
        let line = Curve::Line(Line::new(crossing(), Vec3::X).unwrap());
        let bound = Bound {
            edge: seam.id(),
            curve: &line,
            over: Extent1d::new(0.0, 1.0).unwrap(),
            bx: boxed(line.enclose_over(0.0, 1.0)),
            uv: None,
        };
        for n in [10_usize, 40] {
            let shared = vec![&bound; n];
            let ask = |budget: &mut Budget, stop: &Stop| {
                crowns.along(&body, [wall; 2], &shared, 1e-5, budget, stop)
            };
            let mut all = Budget::unlimited();
            assert!(matches!(ask(&mut all, &Stop::new()), Ok(Reading::Clear)));
            // the edge and its two uses
            let units = 3 * n as u64;
            assert_eq!(all.used(), units);
            let exact = &mut Budget::new(units);
            assert!(matches!(ask(exact, &Stop::new()), Ok(Reading::Clear)));
            let less = &mut Budget::new(units - 1);
            assert!(matches!(ask(less, &Stop::new()), Err(Halt::Exhausted)));
            let (stop, mut none) = (Stop::new(), Budget::unlimited());
            stop.set();
            assert!(matches!(ask(&mut none, &stop), Err(Halt::Cancelled)));
            assert_eq!(none.used(), 0);
        }
    }
}
