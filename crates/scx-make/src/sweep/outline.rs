// Written for solidcorex. Apache-2.0.
//! A carried profile's outline as the self-clearance guard reads it (module `clear`, "Outlines
//! apart"): the convex polygon round it, and whether the sections along one stretch of the path
//! lie clear of those along another.
//!
//! The balls of module `clear` read a section by its farthest reach, whichever way it points, so
//! they part the turns of a coil only from a pitch of twice that reach on. Here each section is
//! read where it lies.
//!
//! **The polygon.** Every side is cut, as the rational Bezier it is, until its control points lie
//! within [`FINE`] of the profile's reach of its chord; the profile lies in the convex hull of them
//! all. A line, an arc and their spline copies give the same polygon within that.
//!
//! **A direction.** Let a stretch of path start at `p0` with the unit tangent `t` and the frame `M`
//! that carries the profile's offset `w` (from the path's start) to `p0 + M w`. Further along, at
//! `p`, the frame is `S Q M`: `Q` the least turn taking `t` to the tangent there, by an angle of at
//! most `T`, about an axis `k` square to `t`; `S` a turn by at most `s` (the twist left between the
//! least turn and the frame, [`Carried::spin`]). For a unit `d` and `v = M w = a t + u`, `u` square
//! to `t`:
//!
//! `d . (Q v - v) = sin d . (k x v) + (1 - cos) d . (k x (k x v))`
//!
//! and `k x u` runs along `t`, so its size is at most `T (|a| + |v| |d . t|) + T^2 |v| / 2`; `S`
//! adds at most `s |v|`. With `d . p` read over the stretch's own control points, or for a run of
//! stretches as `d . t` times its length and half its curvature times the square of that, this bounds `d`
//! times every point of every section of the stretch. Two stretches whose intervals lie more than
//! the zone apart along one `d` have no two sections that meet.
//!
//! Any `d` proves. The ones tried are square to the path, where the bound is of second order in the
//! stretch's length but for the profile's own lean (`a`): the direction between the nearest points of
//! the two first sections seen along the path (Gilbert, Johnson and Keerthi's walk in the plane).

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::polygon::convex_hull;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;

use crate::frames::Rotation;

/// How far the polygon may stand off the profile, over the profile's reach.
const FINE: f64 = 1e-5;
/// The most times one side is halved: a side of any shape the sweep takes is within [`FINE`] long
/// before, and one that isn't keeps its last control points, which hold it all the same.
const DEEPEST: u32 = 12;
/// The most directions tried for a pair of stretches about one axis.
const WALKED: usize = 12;
/// What one question costs at most, in the units of the guard's budget: the directions about both
/// axes.
pub(super) const ASKED: usize = 2 * WALKED;

/// A homogeneous control point `[x w, y w, w]` of a side.
type H2 = [f64; 3];

/// The convex polygon round a profile, and where its points lie from the path's start.
#[derive(Debug, Clone, PartialEq)]
pub struct Outline {
    /// Its corners in the profile's plane, counter-clockwise.
    corners: Vec<Point2>,
    /// The angle of each side's outward normal from the first's, rising, in `[0, 2 pi)`.
    normals: Vec<f64>,
    /// The first side's outward normal's own angle.
    first: f64,
    /// The plane's origin from the path's start, and its unit axes.
    origin: Vec3,
    x: Vec3,
    y: Vec3,
    /// The path's unit tangent at its start.
    tangent: Vec3,
    /// The farthest a corner lies from the path's start.
    reach: f64,
    /// The most a corner's offset from the path's start runs along its tangent.
    along: f64,
}

/// A stretch of path with its sections' frame.
pub(super) struct Carried<'a> {
    /// Its start.
    pub(super) from: Point3,
    /// Its unit tangent there, and how far that may be off.
    pub(super) tangent: (Vec3, f64),
    /// Points whose convex hull holds it; none for a run of several, which `long` and `strays`
    /// bound.
    pub(super) hull: &'a [Point3],
    /// The most a run goes on from `from`, either way, and the most it strays there from the line
    /// along the tangent: 0 for a stretch given by its hull.
    pub(super) long: f64,
    pub(super) strays: f64,
    /// The frame carrying the path's start's section to its start.
    pub(super) frame: Rotation,
    /// The most its tangent turns.
    pub(super) turn: f64,
    /// The most its frames turn about the tangent besides.
    pub(super) spin: f64,
}

/// One stretch's first section, its axes carried.
struct Placed<'a> {
    of: &'a Carried<'a>,
    /// Where the plane's origin goes, and its axes.
    at: Point3,
    x: Vec3,
    y: Vec3,
    /// The part of the bound that no direction changes, and what `|d . t|` is multiplied by.
    fixed: f64,
    leaning: f64,
}

impl Placed<'_> {
    /// How much farther along the unit `d` than its first section any section of the stretch
    /// reaches, at most (module docs): what the stretch itself runs, and what its frames turn.
    fn past(&self, d: Vec3) -> f64 {
        let run = (self.of.hull.iter())
            .map(|p| d.dot(*p - self.of.from))
            .fold(0.0_f64, f64::max);
        let along = d.dot(self.of.tangent.0).abs();
        run + (along + self.of.tangent.1) * self.of.long
            + self.of.strays
            + self.fixed
            + self.leaning * along
    }
}

impl Outline {
    /// The polygon round `sides` drawn in `plane`, for a path leaving `start` along `tangent`.
    /// `spend` is asked for the work before it is done. `None` for a profile without an area's
    /// worth of corners (three) or a point that isn't finite.
    ///
    /// # Errors
    ///
    /// What `spend` gives.
    pub fn of<E>(
        sides: &[Segment],
        plane: &Frame,
        (start, tangent): (Point3, UnitVec3),
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        spend(sides.len())?;
        let drawn = super::walls::farthest(sides);
        let fine = FINE * drawn;
        let mut found = Vec::new();
        for side in sides {
            controls(side, fine, &mut found, spend)?;
        }
        spend(found.len())?;
        if !found.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
            return Ok(None);
        }
        let corners = convex_hull(found, |p| p);
        if corners.len() < 3 {
            return Ok(None);
        }
        let side = |i: usize| {
            let n = corners.len();
            let [a, b] = [i % n, (i + 1) % n].map(|i| corners.get(i).copied());
            b.unwrap_or(Point2::ORIGIN) - a.unwrap_or(Point2::ORIGIN)
        };
        // the outward normal of a side run counter-clockwise
        let first = fmath::atan2(-side(0).x, side(0).y);
        // added up side by side, so that two sides in line but for rounding never fall back
        let mut turned = 0.0_f64;
        let normals = (0..corners.len())
            .map(|i| {
                if i > 0 {
                    let (a, b) = (side(i - 1), side(i));
                    turned += fmath::atan2(cross(a, b), a.dot(b)).max(0.0);
                }
                turned
            })
            .collect();
        let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
        let origin = plane.origin() - start;
        let tangent = tangent.as_vec();
        let (mut reach, mut along) = (0.0_f64, 0.0_f64);
        for c in &corners {
            let w = origin + x * c.x + y * c.y;
            reach = reach.max(w.length());
            along = along.max(w.dot(tangent).abs());
        }
        let size = origin.length() + drawn;
        Ok(Some(Self {
            corners,
            normals,
            first,
            origin,
            x,
            y,
            tangent,
            reach: reach + gamma(16) * size,
            along: along + gamma(16) * size,
        }))
    }

    /// The corner farthest along `d`: the one between the two sides whose normals `d` lies
    /// between, or beside it where rounding says so.
    fn farthest(&self, d: Vec2) -> Point2 {
        let n = self.corners.len();
        let off = (fmath::atan2(d.y, d.x) - self.first).rem_euclid(core::f64::consts::TAU);
        let at = self.normals.partition_point(|&a| a <= off);
        let of = |i: usize| self.corners.get(i % n).copied().unwrap_or(Point2::ORIGIN);
        // a neighbour each way: an angle off by rounding steps over one corner at most, or over
        // several that lie in line within it
        [of(at), of(at + n - 1), of(at + 1)]
            .into_iter()
            .max_by(|a, b| (d.x * a.x + d.y * a.y).total_cmp(&(d.x * b.x + d.y * b.y)))
            .unwrap_or(Point2::ORIGIN)
    }

    fn place<'a>(&self, of: &'a Carried<'a>) -> Placed<'a> {
        let (t, off) = of.tangent;
        // the frame carries the path's start's tangent to the one here, but for its own error
        let astray = off + (t - of.frame.apply(self.tangent)).length();
        let turn = of.turn;
        let fixed = turn * (self.along + self.reach * astray)
            + 0.5 * turn * turn * self.reach
            + of.spin * self.reach;
        Placed {
            of,
            at: of.from + of.frame.apply(self.origin),
            x: of.frame.apply(self.x),
            y: of.frame.apply(self.y),
            fixed: fixed * (1.0 + gamma(16)),
            leaning: turn * self.reach * (1.0 + gamma(16)),
        }
    }

    /// The most `d` times a point of any section along `of`.
    #[cfg(test)]
    pub(super) fn most(&self, of: &Carried<'_>, d: Vec3) -> f64 {
        let s = self.place(of);
        d.dot(self.tip(&s, d).to_vec()) + s.past(d)
    }

    /// The point of the section `s` farthest along `d`.
    fn tip(&self, s: &Placed<'_>, d: Vec3) -> Point3 {
        let c = self.farthest(Vec2::new(d.dot(s.x), d.dot(s.y)));
        s.at + s.x * c.x + s.y * c.y
    }

    /// Whether no section along `a` comes within `zone` of one along `b` (module docs). `false`
    /// says nothing.
    pub(super) fn apart(&self, a: &Carried<'_>, b: &Carried<'_>, zone: f64) -> bool {
        let (pa, pb) = (self.place(a), self.place(b));
        // no direction shows more than the whole of both
        let far = (pb.at - pa.at).length() + 2.0 * self.reach;
        if !(far.is_finite() && pa.fixed + pb.fixed + zone < far) {
            return false;
        }
        let (ta, tb) = (a.tangent.0, b.tangent.0);
        if self.seen_along(ta, &pa, &pb, zone) {
            return true;
        }
        // perf: two stretches that run one way look the same along either
        ta.cross(tb).length() > ONE_WAY && self.seen_along(tb, &pa, &pb, zone)
    }

    /// [`Outline::apart`] by the directions square to `axis`.
    fn seen_along(&self, axis: Vec3, a: &Placed<'_>, b: &Placed<'_>, zone: f64) -> bool {
        let Some(axis) = axis.normalized() else {
            return false;
        };
        let e1 = axis.any_perp().as_vec();
        let e2 = axis.as_vec().cross(e1);
        let flat = |v: Vec3| Vec2::new(v.dot(e1), v.dot(e2));
        // the nearest point to the origin found so far of the second section less the first, both
        // seen along the axis, and the one or two points it lies between
        let mut near = flat(b.at - a.at);
        let mut held: [Option<Vec2>; 2] = [None; 2];
        for _ in 0..WALKED {
            let size = fmath::hypot(near.x, near.y);
            if size <= zone {
                return false;
            }
            let d2 = near * (1.0 / size);
            let d = e1 * d2.x + e2 * d2.y;
            let (to, from) = (self.tip(b, -d), self.tip(a, d));
            if self.parts(d, (a, from), (b, to), zone) {
                return true;
            }
            let p = flat(to - from);
            // no nearer point: this is the widest the two show (the first try is no point of theirs)
            if held[0].is_some() && d2.dot(p) >= size * NEAREST {
                return false;
            }
            let Some((next, kept)) = nearest(p, held) else {
                return false;
            };
            (near, held) = (next, kept);
        }
        false
    }

    /// Whether `d` shows every section along `a` more than `zone` before every one along `b`,
    /// `from` and `to` their first sections' points nearest each other along it.
    fn parts(
        &self,
        d: Vec3,
        (a, from): (&Placed<'_>, Point3),
        (b, to): (&Placed<'_>, Point3),
        zone: f64,
    ) -> bool {
        let size = [a.of.from, b.of.from, from, to]
            .iter()
            .map(|p| p.to_vec().length())
            .fold(self.reach, f64::max);
        let slack = a.past(d) + b.past(-d) + gamma(128) * size;
        d.dot(to - from) > slack * (1.0 + gamma(8)) + zone
    }
}

/// Two unit tangents whose cross product is no longer than this run one way.
const ONE_WAY: f64 = 0.1;
/// The walk ends where the next point brings the nearest one no closer than to this share of it.
const NEAREST: f64 = 1.0 - 1e-6;

/// The point nearest the origin of the triangle (or the line) of `p` and the points `held`, and the
/// points it lies between. `None` where the origin is inside.
fn nearest(p: Vec2, held: [Option<Vec2>; 2]) -> Option<(Vec2, [Option<Vec2>; 2])> {
    let on = |q: Vec2| {
        let along = q - p;
        let long = along.dot(along);
        let s = if long > 0.0 {
            (-p.dot(along) / long).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (p + along * s, [Some(p), (s > 0.0).then_some(q)])
    };
    match held {
        [Some(a), Some(b)] => {
            let (ab, bp, pa) = (cross(a, b), cross(b, p), cross(p, a));
            let inside = (ab > 0.0 && bp > 0.0 && pa > 0.0) || (ab < 0.0 && bp < 0.0 && pa < 0.0);
            if inside {
                return None;
            }
            let (x, y) = (on(a), on(b));
            Some(if x.0.dot(x.0) <= y.0.dot(y.0) { x } else { y })
        }
        [Some(a), None] | [None, Some(a)] => Some(on(a)),
        [None, None] => Some((p, [Some(p), None])),
    }
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// Adds points whose convex hull holds `side` to `found`, none farther than `fine` from it.
fn controls<E>(
    side: &Segment,
    fine: f64,
    found: &mut Vec<Point2>,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    let plain = |p: Point2| [p.x, p.y, 1.0];
    let heavy = |p: Point2, w: f64| [p.x * w, p.y * w, w];
    match *side {
        Segment::Line { start, end } => {
            found.extend([start, end]);
            Ok(())
        }
        Segment::Circle { centre, radius, .. } => {
            let w = core::f64::consts::FRAC_1_SQRT_2;
            let at = |x: f64, y: f64| Point2::new(centre.x + radius * x, centre.y + radius * y);
            for (x, y) in [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)] {
                let quarter = [
                    plain(at(x, y)),
                    heavy(at(x - y, y + x), w),
                    plain(at(-y, x)),
                ];
                halved(&quarter, fine, found, spend)?;
            }
            Ok(())
        }
        Segment::Arc { .. } | Segment::Ellipse { .. } => {
            let Some(pieces) = side.conic_pieces() else {
                // nothing holds it: a point that isn't finite, which no outline is made of
                found.push(Point2::new(f64::NAN, f64::NAN));
                return Ok(());
            };
            for k in 0..pieces.pieces() {
                if let Some([a, b, c]) = pieces.controls.get(2 * k..2 * k + 3) {
                    halved(
                        &[plain(*a), heavy(*b, pieces.weight), plain(*c)],
                        fine,
                        found,
                        spend,
                    )?;
                }
            }
            Ok(())
        }
        Segment::Cubic { start, c1, c2, end } => {
            halved(&[start, c1, c2, end].map(plain), fine, found, spend)
        }
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => halved(
            &[plain(start), heavy(apex, weight), plain(end)],
            fine,
            found,
            spend,
        ),
        Segment::Bezier(b) => {
            let at: Vec<H2> = b.controls().iter().map(|&p| plain(p)).collect();
            halved(&at, fine, found, spend)
        }
        // a kind not known here: a point that isn't finite, which no outline is made of
        _ => {
            found.push(Point2::new(f64::NAN, f64::NAN));
            Ok(())
        }
    }
}

/// Adds the control points of the pieces of the rational Bezier `whole`, halved until they lie
/// within `fine` of their chord.
fn halved<E>(
    whole: &[H2],
    fine: f64,
    found: &mut Vec<Point2>,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    let mut left = vec![(whole.to_vec(), 0_u32)];
    while let Some((piece, deep)) = left.pop() {
        spend(piece.len())?;
        let at: Vec<Point2> = piece
            .iter()
            .map(|&[x, y, w]| Point2::new(x / w, y / w))
            .collect();
        let (Some(&a), Some(&b)) = (at.first(), at.last()) else {
            continue;
        };
        let long = b - a;
        let off = at.iter().map(|&p| {
            let to = p - a;
            let square = long.dot(long);
            let s = if square > 0.0 {
                (to.dot(long) / square).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let by = to - long * s;
            fmath::hypot(by.x, by.y)
        });
        let flat = off.fold(0.0_f64, f64::max) <= fine;
        if !flat
            && deep < DEEPEST
            && let Ok((first, second)) = scx_nurbs::bezier::split(&piece, 0.5)
        {
            left.push((second, deep + 1));
            left.push((first, deep + 1));
            continue;
        }
        found.extend(at);
    }
    Ok(())
}
