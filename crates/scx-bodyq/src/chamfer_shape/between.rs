// Written for solidcorex. Apache-2.0.
//! What lies between the places [`chamfer_shape`](super) reads: bounds, never readings.
//!
//! A pair of faces that one translation or one turn carries into themselves ([`Motion`]) has the same section all
//! along. There the virtual edge is one point of the section, and what is left to bound is how far the edges wander
//! from place to place, which the hulls of their control points say. A pair with no such motion has readings alone,
//! and no answer that needs more is taken from it.

use std::collections::VecDeque;

use scx_curve::{Curve, enclosure_units};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::{BezierPatch, CutGaps};

use super::{ACROSS, ALONG, Beyond, Place, Read, Rim, Run, Side, Work, off_segment};
use crate::error::BodyqError;
use crate::reads::face_contains_paid;
use scx_brep::FaceId;

/// Patches of a strip's net looked at before it is left untold whether its section is straight.
const PATCHES: usize = 4096;
/// Pieces of an edge looked at between two places.
const PIECES: usize = 64;

/// What carries both faces of a pair into themselves.
#[derive(Debug, Clone, Copy)]
pub(super) enum Motion {
    /// A translation along the unit vector.
    Along(Vec3),
    /// A turn about the axis through the point, along the unit vector.
    About(Point3, Vec3),
}

impl Motion {
    /// Where `x` lies in the section: across the translation, or its distance from the axis and its height.
    pub(super) fn flat(self, x: Point3) -> Vec3 {
        match self {
            Self::Along(t) => {
                let d = x.to_vec();
                d - t * d.dot(t)
            }
            Self::About(o, z) => {
                let d = x - o;
                let h = d.dot(z);
                Vec3::new((d - z * h).length(), h, 0.0)
            }
        }
    }

    /// The direction `d` at `x`, in the section.
    fn flat_way(self, x: Point3, d: Vec3) -> Vec3 {
        match self {
            Self::Along(t) => d - t * d.dot(t),
            Self::About(_, z) => {
                let out = self.out(x);
                Vec3::new(d.dot(out), d.dot(z), 0.0)
            }
        }
    }

    /// The unit vector from the axis to `x`, or zero.
    fn out(self, x: Point3) -> Vec3 {
        let Self::About(o, z) = self else {
            return Vec3::ZERO;
        };
        let d = x - o;
        let d = d - z * d.dot(z);
        d.length_and_unit().map_or(Vec3::ZERO, |(_, u)| u.as_vec())
    }

    /// The point of the section through `x` that lies at `flat` in it.
    fn lifted(self, x: Point3, flat: Vec3) -> Point3 {
        match self {
            Self::Along(t) => Point3::ORIGIN + flat + t * x.to_vec().dot(t),
            Self::About(o, z) => o + self.out(x) * flat.x + z * flat.y,
        }
    }

    /// The normal of the section through `x`, the way the motion goes.
    fn way(self, x: Point3) -> Vec3 {
        match self {
            Self::Along(t) => t,
            Self::About(_, z) => z.cross(self.out(x)),
        }
    }

    /// A point of the section through `x` that its plane is held by.
    const fn base(self, x: Point3) -> Point3 {
        match self {
            Self::Along(_) => x,
            Self::About(o, _) => o,
        }
    }
}

/// The part of the segment from `a` to `b` where `height`, linear along it, is at least `least`.
fn clipped([a, b]: [Point3; 2], height: impl Fn(Point3) -> f64, least: f64) -> Option<[Point3; 2]> {
    let (ha, hb) = (height(a) - least, height(b) - least);
    match (ha >= 0.0, hb >= 0.0) {
        (true, true) => Some([a, b]),
        (false, false) => None,
        (from, _) => {
            let cut = a + (b - a) * (ha / (ha - hb));
            Some(if from { [a, cut] } else { [cut, b] })
        }
    }
}

/// How far the curve between two points of it, and what it bends between them, may leave the chord: the distance, and
/// how much longer than the chord it can be.
pub(super) fn stray(curve: &Curve, [s, t]: [f64; 2], [p, q]: [Point3; 2]) -> [f64; 2] {
    if matches!(curve, Curve::Line(_)) || s >= t {
        return [0.0; 2];
    }
    let Some((points, error)) = curve.hull_points(s, t) else {
        return [f64::INFINITY; 2];
    };
    let error = error * 3.0_f64.sqrt();
    let off = points
        .iter()
        .map(|x| off_segment(x.to_vec(), p.to_vec(), q.to_vec()))
        .fold(0.0, f64::max);
    // a Bezier piece is no longer than its control polygon
    let long: f64 = points
        .windows(2)
        .map(|w| match w {
            [a, b] => a.distance(*b) + 2.0 * error,
            _ => 0.0,
        })
        .sum();
    [off + error, (long - p.distance(q)).max(0.0)]
}

/// One way a net is drawn straight on, and how far its rows are off that; `None` where neither way is.
fn extruded(net: &scx_nurbs_surface::NurbsSurface<3>) -> Option<(Vec3, f64)> {
    let points = net.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    let at = |i: usize, j: usize| points.get(i, j).map(|p| Vec3::new(p[0], p[1], p[2]));
    let weight = |i: usize, j: usize| match net.weights() {
        Some(w) => w.get(i, j).copied().unwrap_or(f64::NAN),
        None => 1.0,
    };
    let mut best: Option<(Vec3, f64)> = None;
    for turned in [false, true] {
        let (n, m) = if turned { (cols, rows) } else { (rows, cols) };
        let p = |i: usize, j: usize| if turned { at(j, i) } else { at(i, j) };
        let w = |i: usize, j: usize| if turned { weight(j, i) } else { weight(i, j) };
        let Some((_, t)) = (p(n - 1, 0)? - p(0, 0)?).length_and_unit() else {
            continue;
        };
        let t = t.as_vec();
        let mut off = 0.0_f64;
        for i in 0..n {
            let way = (p(i, 0)? - p(0, 0)?).dot(t);
            for j in 0..m {
                off = off.max((p(i, j)? - p(0, j)? - t * way).length());
                let apart = w(i, j) * w(0, 0) - w(i, 0) * w(0, j);
                if apart.abs() > 1e-12 * (w(i, j) * w(0, 0)).abs() || apart.is_nan() {
                    off = f64::INFINITY;
                }
            }
        }
        if best.is_none_or(|(_, x)| off < x) {
            best = Some((t, off));
        }
    }
    best.filter(|(_, off)| off.is_finite())
}

impl<'a> Work<'a, '_> {
    /// What carries `a` and `b` into themselves, and how far they may leave themselves on the way from one end of `over` to
    /// the other. `None` where nothing does to within the resolution.
    pub(super) fn motion(
        &mut self,
        [a, b]: [&Surface; 2],
        over: &[Rim<'a>],
    ) -> Result<Option<(Motion, f64)>, BodyqError> {
        let mut nets = [None, None];
        let drawn = [a, b].map(super::drawn);
        let [a, b] = drawn.each_ref();
        for (net, s) in nets.iter_mut().zip([a, b]) {
            if let Surface::Nurbs(n) = s {
                self.pay(2 * n.points().points().len())?;
                *net = extruded(n);
            }
        }
        let mut ways: Vec<Motion> = Vec::new();
        for (s, net) in [a, b].into_iter().zip(&nets) {
            if let Some((t, _)) = net {
                ways.push(Motion::Along(*t));
            }
            let frame = match s {
                Surface::Cylinder(c) => {
                    ways.push(Motion::Along(*c.frame().z()));
                    c.frame()
                }
                Surface::Cone(c) => c.frame(),
                Surface::Torus(c) => c.frame(),
                _ => continue,
            };
            ways.push(Motion::About(frame.origin(), *frame.z()));
        }
        let centre = |s: &Surface| match s {
            Surface::Sphere(c) => Some(c.frame().origin()),
            _ => None,
        };
        match (a, b) {
            (Surface::Plane(p), Surface::Plane(q)) => {
                let t = p.frame().z().cross(*q.frame().z()).length_and_unit();
                ways.extend(t.map(|(_, t)| Motion::Along(t.as_vec())));
            }
            (Surface::Plane(p), s) | (s, Surface::Plane(p)) => {
                ways.extend(centre(s).map(|c| Motion::About(c, *p.frame().z())));
            }
            _ => {
                if let (Some(c), Some(d)) = (centre(a), centre(b)) {
                    let z = (d - c).length_and_unit();
                    ways.extend(z.map(|(_, z)| Motion::About(c, z.as_vec())));
                }
            }
        }
        let points = || over.iter().flat_map(|r| &r.run.points).map(|(_, p)| *p);
        self.pay(points().count() * ways.len().max(1))?;
        let Some(first) = points().next() else {
            return Ok(None);
        };
        let size = 2.0 * points().map(|p| p.distance(first)).fold(0.0, f64::max);
        let mut best: Option<(Motion, f64)> = None;
        for way in ways {
            let far = match way {
                Motion::Along(_) => size,
                Motion::About(..) => points().map(|p| way.flat(p).x).fold(0.0, f64::max),
            };
            let off: f64 = [(a, &nets[0]), (b, &nets[1])]
                .into_iter()
                .map(|(s, net)| misfit(s, net.as_ref(), way, far))
                .sum();
            if off <= self.approx && best.is_none_or(|(_, x)| off < x) {
                best = Some((way, off));
            }
        }
        Ok(best)
    }

    /// What the edge can do between the places at `s` and `t`, whose points are `ends`, where a translation carries the two
    /// faces into themselves: the least and the greatest distance from the virtual edge point `v`, how far it may leave the
    /// face across `normal`, and how far it may go from its second end, all in the section. The control points say each.
    pub(super) fn carried_along(
        &mut self,
        run: &Run<'_>,
        way: Motion,
        ([s, t], ends): ([f64; 2], [Point3; 2]),
        (v, normal): (Point3, Vec3),
    ) -> Result<Option<[f64; 4]>, BodyqError> {
        let v = way.flat(v);
        let [from, to] = ends.map(|p| way.flat(p));
        let Some((_, out)) = ((from - v) + (to - v)).length_and_unit() else {
            return Ok(None);
        };
        let mut all = [f64::INFINITY, 0.0, 0.0, 0.0];
        let mut add = |x: Vec3, error: f64| {
            let d = x - v;
            all = [
                all[0].min(d.dot(out.as_vec()) - error),
                all[1].max(d.length() + error),
                all[2].max((x - to).dot(normal).abs() + error),
                all[3].max((x - to).length() + error),
            ];
        };
        add(from, 0.0);
        add(to, 0.0);
        if matches!(run.curve, Curve::Line(_)) {
            return Ok(Some(all));
        }
        // the hull of a quarter of the way is some sixteen times as near the curve as that of the whole
        for k in 0..4 {
            self.pay(enclosure_units(run.curve) as usize)?;
            let at = |k: i32| s + (t - s) * (f64::from(k) / 4.0);
            let Some((points, error)) = run.curve.hull_points(at(k), at(k + 1)) else {
                return Ok(None);
            };
            for x in points {
                add(way.flat(x), 2.0 * error);
            }
        }
        Ok(Some(all))
    }

    /// How far the part of an edge between the places at `s` and `t` may leave the straight way between them in the
    /// section. Infinite where nothing bounds it.
    pub(super) fn wander(
        &mut self,
        run: &Run<'_>,
        way: Motion,
        [s, t]: [f64; 2],
        ends: [Point3; 2],
    ) -> Result<f64, BodyqError> {
        let curve = run.curve;
        let (Motion::About(o, z), false) = (way, s >= t) else {
            self.pay(enclosure_units(curve) as usize)?;
            return Ok(stray(curve, [s, t], ends)[0]);
        };
        if let Some(off) = run.round(way) {
            return Ok(off);
        }
        let [a, b] = ends.map(|p| way.flat(p));
        let fine = 0.05 * self.zone().max(1e-3 * (b - a).length());
        let mut off = 0.0_f64;
        let mut left = vec![(s, t)];
        let mut looked = 0;
        while let Some((lo, hi)) = left.pop() {
            self.pay(enclosure_units(curve) as usize)?;
            looked += 1;
            let jet = curve.enclose_jet_over(lo, hi);
            let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
            let at = way.flat(curve.point(mid));
            let d = jet.d[0];
            let c = jet.point;
            let of = |x: f64| Ivl { lo: x, hi: x };
            let r = Vec3::new(c.x - of(o.x), c.y - of(o.y), c.z - of(o.z));
            let axis = Vec3::new(of(z.x), of(z.y), of(z.z));
            let (rise, height) = (d.dot(axis), r.dot(axis));
            // half the change of the squared distance from the axis
            let turn = (r.dot(d) - height * rise).mag() * half;
            let apart = turn / at.x + rise.mag() * half;
            if apart <= fine || (looked >= PIECES && apart.is_finite()) {
                off = off.max(off_segment(at, a, b) + 2.0 * apart);
            } else if looked >= PIECES || lo >= mid || mid >= hi {
                return Ok(f64::INFINITY);
            } else {
                left.extend([(mid, hi), (lo, mid)]);
            }
        }
        Ok(off)
    }

    /// The least and the greatest full width of `side` on any section near `place`, as far as the places on either side of
    /// it, for the setback there between `back`. An edge met there that no section has been read at leaves it open.
    pub(super) fn reaches(
        &mut self,
        side: &Side<'_>,
        rims: &[Rim<'_>],
        (place, back): (&Place, [f64; 2]),
        way: Option<(Motion, f64)>,
        beyond: &Beyond,
    ) -> Result<Option<[f64; 2]>, BodyqError> {
        let open = Some([back[0], f64::INFINITY]);
        let Some((way, off)) = way else {
            return Ok(open);
        };
        let here = way.flat(place.at);
        let into = way.flat_way(place.at, place.into);
        let plane = matches!(side.read.surface, Surface::Plane(_));
        let (first, last) = (way.way(place.from), way.way(place.to));
        let ahead = way.way(place.at).dot(place.to - place.from);
        let signed = if ahead < 0.0 { -1.0 } else { 1.0 };
        let turns = matches!(way, Motion::About(..));
        // (least, greatest distance, what it says of the width) of each piece met
        let mut met: Vec<(f64, f64, Option<[f64; 2]>)> = Vec::new();
        let mut ends = f64::INFINITY;
        for mirror in [1.0, -1.0] {
            if mirror < 0.0 && !turns {
                break;
            }
            let sign = signed * mirror;
            let behind = |x: Point3| sign * first.dot(x - way.base(place.from));
            let before = |x: Point3| -sign * last.dot(x - way.base(place.to));
            for rim in rims {
                self.pay(rim.run.points.len())?;
                let round = rim.run.round(way);
                // on which side the edge came in, and the farthest it has been since
                let mut came: Option<(bool, f64)> = None;
                let pieces = rim.run.points.windows(2).zip(&rim.run.strays);
                for (k, (pair, bow)) in pieces.enumerate() {
                    let &[(s, a), (t, b)] = pair else { continue };
                    if rim.edge == place.edge && s <= place.span[1] && t >= place.span[0] {
                        came = None;
                        continue;
                    }
                    let slack = bow + place.stray;
                    if k == 0 {
                        came = None;
                    }
                    let outside = |x: Point3| {
                        if behind(x) <= -slack {
                            Some(false)
                        } else if before(x) <= -slack {
                            Some(true)
                        } else {
                            None
                        }
                    };
                    let part =
                        clipped([a, b], behind, -slack).and_then(|p| clipped(p, before, -slack));
                    let Some([p, q]) = part else {
                        came = None;
                        continue;
                    };
                    let flat = |x: Point3| {
                        let f = way.flat(x);
                        if turns {
                            Vec3::new(mirror * f.x, f.y, 0.0)
                        } else {
                            f
                        }
                    };
                    let (mut c, mut d) = (flat(p) - here, flat(q) - here);
                    let mut loose = off + place.wander;
                    if let Some(round) = round {
                        (c, d) = (flat(a) - here, flat(b) - here);
                        loose += round;
                    } else {
                        loose += bow;
                        if turns {
                            // the distance from the axis bends between the two
                            let (l, near) = (p.distance(q), flat(p).x.abs().min(flat(q).x.abs()));
                            loose += if near > l {
                                l * l / (8.0 * (near - 0.5 * l))
                            } else {
                                l
                            };
                        }
                    }
                    let farthest = c.length().max(d.length()) + loose;
                    if let Some(from) = outside(a) {
                        came = Some((from, farthest));
                    } else if let Some((_, far)) = &mut came {
                        *far = far.max(farthest);
                    }
                    let (hc, hd) = (into.dot(c), into.dot(d));
                    let edge = self.approx;
                    if hc.max(hd) + loose > edge {
                        // what lies on the far side of the strip's edge is not met
                        if hc.min(hd) + loose <= edge && (hc - hd).abs() > 0.0 {
                            let cut = c + (d - c) * ((hc + loose - edge) / (hc - hd));
                            if hc < hd { c = cut } else { d = cut }
                        }
                        let nearest = (off_segment(Vec3::ZERO, c, d) - loose).max(0.0);
                        let (mut may, mut must) = (true, true);
                        if !plane {
                            // in the section through the place, which every other one is like
                            let apart = 0.5 * (c - d).length() + loose;
                            let to = (c + d) * 0.5;
                            let mid = way.lifted(place.at, here + to * 0.5);
                            let way = to.length();
                            let on = self.foot(&side.read.surface, None, mid)?;
                            let on = on.map_or(f64::INFINITY, |(x, _)| x.distance(mid));

                            may = on - apart <= ALONG * (way + apart) || on.is_infinite();
                            must = on + apart <= ALONG * (way - apart);
                        }
                        if may {
                            let cut = beyond.cuts.get(&rim.face);
                            let known = cut.zip(beyond.edges.get(&rim.edge)).map(|(cut, &lies)| {
                                let low = cut.can_be(back[0] + nearest, lies);
                                let high = cut.can_be(back[1] + farthest, lies);
                                [low[0].min(high[0]), low[1].max(high[1])]
                            });
                            met.push((nearest, farthest, known));
                        }
                        if !must {
                            came = None;
                        }
                    } else {
                        came = None;
                    }
                    if let (Some((from, far)), Some(to)) = (came, outside(b))
                        && from != to
                    {
                        ends = ends.min(far);
                    }
                }
            }
        }
        if met.is_empty() {
            return Ok(None);
        }
        let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
        for (near, _, known) in met {
            if near > ends {
                continue;
            }
            let [low, high] = known.unwrap_or([back[0], f64::INFINITY]);
            (least, most) = (least.min(low), most.max(high));
        }
        Ok(Some([
            least,
            if ends.is_finite() {
                most
            } else {
                f64::INFINITY
            },
        ]))
    }

    /// Whether the section of the strip's `faces` is straight within `within` on every section of the run, and not only
    /// where it was read: `p` and `q` are its two ends on one of them, which the others leave by no more than `within`
    /// leaves out. `Some(false)` where a point of the strip is found that is farther off; `None` where neither is shown.
    pub(super) fn straight_all_along(
        &mut self,
        faces: &[FaceId],
        [p, q]: [Point3; 2],
        way: Option<(Motion, f64)>,
        within: f64,
    ) -> Result<Option<bool>, BodyqError> {
        let mut all = Some(true);
        let mut seen: Vec<Surface> = Vec::new();
        for &face in faces {
            self.pay(1 + seen.len())?;
            let Read { surface, over, off } = self.surface(face)?;
            if seen.contains(&surface) {
                continue;
            }
            let told = match (&surface, way) {
                // a plane is cut in lines
                (Surface::Plane(_), _) => Some(true),
                (_, None) => None,
                (Surface::Nurbs(_), Some((way, loose))) => {
                    self.net_straight(face, (&surface, over), [p, q], way, within - loose)?
                }
                (s, Some((way, _))) => self.section_straight(s, [p, q], way, within - off)?,
            };
            match told {
                Some(false) => return Ok(told),
                Some(true) => {}
                None => all = None,
            }
            seen.push(surface);
        }
        Ok(all)
    }

    /// As [`Work::straight_all_along`] for an analytic surface that the motion carries into itself: one section says it. Its
    /// distance from the chord changes its slope by at most twice the greatest curvature on a unit of way.
    fn section_straight(
        &mut self,
        s: &Surface,
        [p, q]: [Point3; 2],
        way: Motion,
        within: f64,
    ) -> Result<Option<bool>, BodyqError> {
        let far = way.flat(p).length().max(way.flat(q).length());
        if within <= 0.0 || misfit(s, None, way, far) > self.approx {
            return Ok(None);
        }
        // a plane through the axis cuts these in lines
        if matches!(
            (s, way),
            (Surface::Cone(_) | Surface::Cylinder(_), Motion::About(..))
        ) {
            return Ok(Some(true));
        }
        let chord = p.distance(q);
        let Some((at, uv)) = self.foot(s, None, p)? else {
            return Ok(None);
        };
        let bend = self.bend(s, (at, uv), 2.0 * chord)?;
        if !bend.is_finite() {
            return Ok(None);
        }
        // `2 k h^2 / 8` is half of what is allowed
        let n = (chord * (0.5 * bend / within).sqrt())
            .ceil()
            .max(ACROSS.len() as f64);
        if n > 1024.0 {
            return Ok(None);
        }
        let bow = 0.25 * bend * (chord / n) * (chord / n);
        let mut all = Some(true);
        for k in 0..=n as usize {
            let x = p + (q - p) * (k as f64 / n);
            let Some((on, _)) = self.foot(s, None, x)? else {
                return Ok(None);
            };
            let d = on.distance(x);
            if d > within + 2.0 * self.approx {
                return Ok(Some(false));
            }
            if d + bow > within || d * bend > 0.5 {
                all = None;
            }
        }
        Ok(all)
    }

    /// As [`Work::straight_all_along`] for a net: every part of it lies as near the chord as the hull of its control points,
    /// and a part that isn't near enough is halved.
    fn net_straight(
        &mut self,
        face: FaceId,
        (s, over): (&Surface, scx_num::extent2d::Extent2d),
        [p, q]: [Point3; 2],
        way: Motion,
        within: f64,
    ) -> Result<Option<bool>, BodyqError> {
        let (from, to) = (way.flat(p), way.flat(q));
        let Some((chord, along)) = (to - from).length_and_unit() else {
            return Ok(None);
        };
        let along = along.as_vec();
        if within <= 0.0 {
            return Ok(None);
        }
        let Some(parts) = s.bezier_parts_over(&over, PATCHES) else {
            return Ok(None);
        };
        let (budget, stop) = (&mut *self.budget, self.stop);
        let made = parts.made(
            &mut CutGaps::default(),
            |units| -> Result<(), BodyqError> {
                stop.check()?;
                Ok(budget.charge(units)?)
            },
            Some,
        )?;
        let Some(mut left) = made.map(VecDeque::<BezierPatch>::from) else {
            return Ok(None);
        };
        let mut looked = left.len();
        // the greater parts first: a part that only just isn't near enough must not use up the look
        while let Some(patch) = left.pop_front() {
            let (m, n) = patch.degrees();
            self.pay((m + 1) * (n + 1))?;
            let (Some(hull), Some(uv)) = (patch.hull(), patch.uv()) else {
                return Ok(None);
            };
            let [across, on] = ranges(hull.points(), way, from, along);
            if across.mag() <= within || on.hi < -within || on.lo > chord + within {
                continue;
            }
            let mid = uv.min().midpoint(uv.max());
            let x = s.point(mid);
            let d = way.flat(x) - from;
            let (off, reach) = ((d - along * d.dot(along)).length(), d.dot(along));
            if off > within + 2.0 * self.approx
                && (0.0..=chord).contains(&reach)
                && face_contains_paid(self.body, face, x, self.budget, self.stop)?
            {
                return Ok(Some(false));
            }
            looked += 2;
            if looked > PATCHES {
                return Ok(None);
            }
            // across the longer way of the two
            let wide = |u: bool| {
                let (a, b) = if u {
                    (
                        scx_num::vector2d::Point2::new(uv.x_min(), mid.y),
                        scx_num::vector2d::Point2::new(uv.x_max(), mid.y),
                    )
                } else {
                    (
                        scx_num::vector2d::Point2::new(mid.x, uv.y_min()),
                        scx_num::vector2d::Point2::new(mid.x, uv.y_max()),
                    )
                };
                s.point(a).distance(x) + s.point(b).distance(x)
            };
            let (a, b) = patch.halves(wide(true) >= wide(false));
            left.extend([a, b]);
        }
        Ok(Some(true))
    }
}

/// How far the points of a hull lie off the line through `from` along `along` in the section, and how far along it.
fn ranges(points: &[[Ivl; 3]], way: Motion, from: Vec3, along: Vec3) -> [Ivl; 2] {
    let mut out: Option<[Ivl; 2]> = None;
    let mut add = |x: [Ivl; 2]| {
        out = Some(out.map_or(x, |o| [o[0].hull(x[0]), o[1].hull(x[1])]));
    };
    let mid = |p: &[Ivl; 3]| Point3::new(p[0].mid(), p[1].mid(), p[2].mid());
    let error = |p: &[Ivl; 3]| p.iter().map(|x| 0.5 * (x.hi - x.lo)).sum::<f64>();
    let ball = |x: f64, r: f64| Ivl {
        lo: x - r,
        hi: x + r,
    };
    match way {
        Motion::Along(t) => {
            let normal = t.cross(along);
            for p in points {
                let (d, e) = (way.flat(mid(p)) - from, error(p));
                add([ball(normal.dot(d), e), ball(along.dot(d), e)]);
            }
        }
        Motion::About(o, z) => {
            // along one direction a point reaches no farther than it lies from the axis, and the first is linear and the
            // second convex: so the control points bound both
            let sum = points.iter().fold(Vec3::ZERO, |s, p| s + way.out(mid(p)));
            let out = sum
                .length_and_unit()
                .map_or(Vec3::ZERO, |(_, u)| u.as_vec());
            for p in points {
                let (x, e) = (mid(p), 2.0 * error(p));
                let h = (x - o).dot(z);
                let of = |r: f64, e: f64| {
                    let d = Vec3::new(r, h, 0.0) - from;
                    let (off, on) = (along.x * d.y - along.y * d.x, along.dot(d));
                    [ball(off, e), ball(on, e)]
                };
                add(of((x - o).dot(out), e));
                add(of(way.flat(x).x, e));
            }
        }
    }
    out.unwrap_or(
        [Ivl {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        }; 2],
    )
}

/// How far `s` may leave itself where `way` carries it over `far`: along the translation, or that far from the axis.
fn misfit(s: &Surface, net: Option<&(Vec3, f64)>, way: Motion, far: f64) -> f64 {
    let axis = |o: Point3, d: Vec3| match way {
        Motion::Along(_) => f64::INFINITY,
        Motion::About(..) => 2.0 * (way.flat(o).x + tilt(way, d) * far),
    };
    match (s, way) {
        (Surface::Plane(p), Motion::Along(t)) => p.frame().z().dot(t).abs() * far,
        (Surface::Plane(p), Motion::About(..)) => 2.0 * tilt(way, *p.frame().z()) * far,
        (Surface::Cylinder(c), Motion::Along(_)) => tilt(way, *c.frame().z()) * far,
        (Surface::Cylinder(c), _) => axis(c.frame().origin(), *c.frame().z()),
        (Surface::Cone(c), _) => axis(c.frame().origin(), *c.frame().z()),
        (Surface::Torus(c), _) => axis(c.frame().origin(), *c.frame().z()),
        (Surface::Sphere(c), Motion::About(..)) => 2.0 * way.flat(c.frame().origin()).x,
        (Surface::Nurbs(_), Motion::Along(_)) => {
            net.map_or(f64::INFINITY, |(t, off)| tilt(way, *t) * far + 2.0 * off)
        }
        _ => f64::INFINITY,
    }
}

/// The sine of the angle between `d` and the motion's direction.
fn tilt(way: Motion, d: Vec3) -> f64 {
    let (Motion::Along(t) | Motion::About(_, t)) = way;
    d.cross(t).length()
}

impl Run<'_> {
    /// How far the edge may leave one circle about the axis of `way`, where it is proved to run along one.
    fn round(&self, way: Motion) -> Option<f64> {
        let (Motion::About(..), Some((c, off))) = (way, &self.arc) else {
            return None;
        };
        let off =
            way.flat(c.frame().origin()).x + tilt(way, *c.frame().z()) * c.radius().mm() + off;
        Some(2.0 * off)
    }
}
