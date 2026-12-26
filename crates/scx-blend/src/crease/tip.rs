// Written for solidcorex. Apache-2.0.
//! The part of a round past a crease that is too thin to cut (row PF7049).
//!
//! A round's end on a cylinder face stops at a crease, a line of the cylinder, where a plane
//! face goes on ([`super::creased`]). Where a rail runs past the crease by so little that the
//! round there is thinner than the resolution, no Boolean cuts that tip, and the round is left
//! on the cylinder over it. That is the same end only where the cylinder and the plane are one
//! to the resolution over the whole tip, the rail's end included ([`Sides::parted`]). The rail's
//! end is then moved along the edge by a known amount, which the body records at its vertex
//! ([`noted`]).

use std::sync::Arc;

use scx_brep::op::{Cx, Mm, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, Changes, Entity};
use scx_num::cert::{Basis, Recorded};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

use crate::InsertError;
use crate::pole_fault::unfinished;

/// The pieces a tip is read in along the rail ([`Sides::parted`]).
const PIECES: u32 = 16;

/// A tip left on the cylinder.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Tip {
    /// Where the rail ends, on the cylinder.
    pub(crate) end: Point3,
    /// Where the plane face would end it.
    pub(crate) on: Point3,
    /// A bound on how far the end moved along the edge, anywhere over the tip.
    pub(crate) moved: f64,
    /// A bound on the area of the tip's end on the plane.
    pub(crate) area: f64,
    /// A bound on the volume between the two ends.
    pub(crate) volume: f64,
}

type V3 = [Ivl; 3];

fn point(p: Point3) -> V3 {
    [p.x.into(), p.y.into(), p.z.into()]
}

fn vector(v: Vec3) -> V3 {
    [v.x.into(), v.y.into(), v.z.into()]
}

fn add([a, b, c]: V3, [x, y, z]: V3) -> V3 {
    [a + x, b + y, c + z]
}

fn sub([a, b, c]: V3, [x, y, z]: V3) -> V3 {
    [a - x, b - y, c - z]
}

fn times([a, b, c]: V3, k: Ivl) -> V3 {
    [a * k, b * k, c * k]
}

fn dot([a, b, c]: V3, [x, y, z]: V3) -> Ivl {
    a * x + b * y + c * z
}

/// The two surfaces of a crease as the body stores them, and the direction of the round's edge
/// away from the end. A surface's height over a point is how far along that direction the line
/// through the point meets it.
pub(super) struct Sides {
    /// A point of the cylinder's axis, the axis's direction and the radius.
    pub(super) cylinder: (Point3, Vec3, f64),
    /// How far off that cylinder the end face may be: a net's, read as the cylinder it stands for.
    pub(super) off: f64,
    /// A point of the plane and its normal.
    pub(super) plane: (Point3, Vec3),
    /// The edge's direction.
    pub(super) edge: Vec3,
}

impl Sides {
    /// The plane's height over `x`, and its slope there. `None` where the edge may run along the
    /// plane.
    fn on_plane(&self, x: V3) -> Option<(Ivl, V3)> {
        let (o, n) = (point(self.plane.0), vector(self.plane.1));
        let rise = dot(vector(self.edge), n);
        if rise.mig() <= 0.0 {
            return None;
        }
        let slope = times(n, Ivl::from(-1.0) / rise);
        Some((dot(sub(o, x), n) / rise, slope))
    }

    /// The cylinder's height over `x`, where the line along the edge crosses it nearest `x`, and
    /// its slope there. `None` where the line may miss or only touch it.
    fn on_cylinder(&self, x: V3) -> Option<(Ivl, V3)> {
        let (o, a, radius) = self.cylinder;
        let (a, d) = (vector(a), vector(self.edge));
        let len2 = dot(a, a);
        let square = |v: V3| sub(v, times(a, dot(v, a) / len2));
        let (w, d) = (square(sub(x, point(o))), square(d));
        let radius = Ivl::from(radius);
        let of = |v: V3| v.into_iter().fold(Ivl::from(0.0), |s, c| s + c.square());
        let (along, back) = (of(d), Ivl::from(0.0) - dot(w, d));
        let c = of(w) - radius.square();
        let under = back.square() - along * c;
        if !under.is_positive() || back.mig() <= 0.0 {
            return None;
        }
        // into the cylinder along the edge, or out of it: the root nearer `x` either way
        let height = if back.is_positive() {
            c / (back + under.sqrt())
        } else {
            c / (back - under.sqrt())
        };
        let from_axis = add(w, times(d, height));
        let into = dot(from_axis, d);
        if into.mig() <= 0.0 {
            return None;
        }
        Some((height, times(from_axis, Ivl::from(-1.0) / into)))
    }

    /// A bound on how far apart along the edge the cylinder and the plane lie anywhere over the
    /// triangle of the rail's foot `foot`, the crease's point `at` on the rail's face and
    /// `at + thick` or `at - thick`, read off the stored surfaces in outward intervals: over each
    /// piece of the way from `at` to `foot`, their distance at the piece's middle and what the
    /// difference of their slopes over the piece adds to it. `None` where the edge may run
    /// along either surface there.
    pub(super) fn parted(&self, at: Point3, foot: Point3, thick: Vec3) -> Option<f64> {
        let (origin, run, thick) = (point(at), sub(point(foot), point(at)), vector(thick));
        let of = |s: f64| Ivl::from(s) / Ivl::from(f64::from(PIECES));
        let either = Ivl::new(-1.0, 1.0);
        let mut most = 0.0_f64;
        for k in 0..PIECES {
            let (lo, hi) = (of(f64::from(k)), of(f64::from(k + 1)));
            let mid = add(origin, times(run, of(f64::from(k) + 0.5)));
            let apart = self.on_cylinder(mid)?.0 - self.on_plane(mid)?.0;
            let piece = add(add(origin, times(run, lo.hull(hi))), times(thick, either));
            let bent = self.on_cylinder(piece)?.1;
            let slope = sub(bent, self.on_plane(piece)?.1);
            // a net off its cylinder is that much further along the edge the steeper it lies
            let off = Ivl::from(self.off) * (Ivl::from(1.0) + dot(bent, bent)).sqrt();
            let half = of(0.5) * Ivl::from(dot(slope, run).mag());
            let bound = Ivl::from(apart.mag()) + half + Ivl::from(dot(slope, thick).mag()) + off;
            if !bound.is_finite() {
                return None;
            }
            most = most.max(bound.hi);
        }
        Some(most)
    }

    /// Where the line through `x` along the edge meets the cylinder and the plane.
    pub(super) fn ends(&self, x: Point3) -> Option<[Point3; 2]> {
        let on = |h: Ivl| h.is_finite().then(|| x + self.edge * h.mid());
        Some([
            on(self.on_cylinder(point(x))?.0)?,
            on(self.on_plane(point(x))?.0)?,
        ])
    }

    /// A bound on how much longer a length on the plane is than its shadow along the edge.
    pub(super) fn lean(&self) -> Option<f64> {
        let (d, n) = (vector(self.edge), vector(self.plane.1));
        let by = (dot(n, n) * dot(d, d)).sqrt() / dot(d, n);
        by.is_finite().then(|| by.mag())
    }
}

fn cross([a, b, c]: V3, [x, y, z]: V3) -> V3 {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

/// `v` over its length; `None` where that may be nothing.
fn over_length(v: V3) -> Option<V3> {
    let len2 = v.into_iter().fold(Ivl::from(0.0), |s, c| s + c.square());
    len2.is_positive()
        .then(|| times(v, Ivl::from(1.0) / len2.sqrt()))
}

/// The unit direction square to the stored directions `l` and `d`, on `toward`'s side, in outward
/// intervals.
pub(super) fn square(l: Vec3, d: Vec3, toward: Vec3) -> Option<[Ivl; 3]> {
    let n = over_length(cross(vector(l), vector(d)))?;
    let to = if l.cross(d).dot(toward) < 0.0 {
        -1.0
    } else {
        1.0
    };
    Some(times(n, Ivl::from(to)))
}

/// The foot of a round on the first of its two plane faces, from the edge, in outward intervals
/// off the stored numbers: the edge's direction `d`, the faces' `normals` and, for a rolling ball,
/// its `radius`. The computed `feet`, this one and the other face's, say which way it is, on which
/// side of a right angle the faces stand, and how far the foot is where no ball does.
pub(super) fn foot(
    feet: [Vec3; 2],
    d: Vec3,
    normals: [Vec3; 2],
    radius: Option<f64>,
) -> Option<[Ivl; 3]> {
    let [f, other] = feet;
    let far = match radius {
        // the ball's radius over the tangent of half the angle between the feet. That angle's
        // cosine is the normals' up to its sign, which the feet tell: by themselves, or near a
        // right angle by which side of its own face each normal has the other's foot. The sum is
        // always of two like signs, so faces near one plane lose nothing
        Some(r) => {
            let [a, b] = normals.map(vector);
            let sine = cross(a, b)
                .into_iter()
                .fold(Ivl::from(0.0), |s, c| s + c.square())
                .sqrt();
            let both = (dot(a, a) * dot(b, b)).sqrt();
            let between = f.dot(other);
            let level = 2.0 * between.abs() < f.length() * other.length();
            let same = if level {
                normals[0].dot(other) * normals[1].dot(f) < 0.0
            } else {
                (between > 0.0) == (normals[0].dot(normals[1]) > 0.0)
            };
            let cos = dot(a, b) * Ivl::from(if same { 1.0 } else { -1.0 });
            let half = if cos.hi < 0.0 {
                sine / (both - cos)
            } else {
                (both + cos) / sine
            };
            Ivl::from(r) * half
        }
        None => Ivl::from(f.length()),
    };
    let along = square(d, normals[0], f)?;
    far.is_finite().then(|| times(along, far))
}

/// How far the rail's foot `foot` from `at` is past the line through `corner` square to the unit
/// `into`, in outward intervals. `at - corner` is formed first, so nothing is lost to where the
/// body stands: the interval is as wide as the foot's own rounding, which grows with the foot.
/// Where it holds zero the rail's end may still be past the line by that much ([`stand`]).
pub(super) fn past(at: Point3, foot: [Ivl; 3], corner: Point3, into: [Ivl; 3]) -> Ivl {
    dot(add(sub(point(at), point(corner)), foot), into)
}

/// Where a rail runs beside a vertex on its way ([`stand`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Stand {
    /// Short of the vertex.
    Short,
    /// Its line is at it, to [`AT`]'s share of the resolution.
    At,
    /// Past it.
    Past,
    /// Not told: the overrun's interval holds zero and is too wide to put the rail at the vertex.
    Untold,
}

/// The most a rail's line may be off a vertex it is said to be at, as a share of the resolution: the
/// roundings of a turned copy are far below it, and nothing the resolution keeps fits in it.
const AT: f64 = 1.0 / 1024.0;

/// Where the rail through `rail` along `d` runs beside the vertex `corner`, `past` being its
/// overrun there ([`past`]). An overrun not told from zero is none only where all of its interval
/// is within [`AT`] of `zone` and so, in outward intervals, is the vertex's distance from the
/// rail's line as built: the overrun is measured along one direction square to the rail only.
/// Nothing is said of where along its line the rail ends.
pub(super) fn stand(past: Ivl, (rail, d): (Point3, Vec3), corner: Point3, zone: f64) -> Stand {
    if past.hi <= 0.0 {
        return Stand::Short;
    }
    if past.lo > 0.0 {
        return Stand::Past;
    }
    let of = |v: V3| v.into_iter().fold(Ivl::from(0.0), |s, c| s + c.square());
    let (d, share) = (vector(d), Ivl::from(AT) * Ivl::from(zone));
    let off = of(cross(sub(point(corner), point(rail)), d));
    if past.mag() <= share.lo && off.hi <= (share.square() * of(d)).lo {
        Stand::At
    } else {
        Stand::Untold
    }
}

/// `at`, the rounded body, with each of `tips` recorded where it is: on the vertex its rail ends
/// at, how far that is from where the plane face would end it; on the body, the part left out
/// ([`Brep::removed`]); and a [`WarningKind::RailEndMoved`] warning. The edges at the vertex and
/// their parameter curves lie on the cylinder as built, so they carry nothing. `None`
/// where no vertex is within the resolution of a rail's end.
// perf: one more finish, only where a tip is left out
pub(super) fn noted(
    at: Brep,
    changes: Changes,
    tips: &[Tip],
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    if tips.is_empty() {
        return Ok(Some((at, changes)));
    }
    let zone = at.resolution().zone().mm();
    let mut draft = at.edit();
    for t in tips {
        let Some((id, p, _)) = at
            .vertices()
            .map(|v| (v.id(), v.point(), v.point().distance(t.end)))
            .min_by(|a, b| a.2.total_cmp(&b.2))
            .filter(|(_, _, off)| *off <= zone)
        else {
            return Ok(None);
        };
        // the Boolean may have made the rail's end one vertex with the crease's, between the two
        let by = t.moved.max(p.distance(t.on));
        let bound = Length::from_mm(by);
        draft.note_removed(Removed {
            how: Removal::Collapsed,
            area: t.area,
            bound: t.volume,
            owed: None,
        });
        if let (Some(acc), Some(v)) = (Accuracy::new(bound), draft.vertex_mut(id)) {
            let wider = v.accuracy.as_deref().is_some_and(|r| r.acc >= acc);
            if !wider {
                // the proofs the vertex owes stay (row PF7569)
                let had = v.accuracy.as_deref().map(|r| r.basis);
                let basis = had.map_or(Basis::Measured, |b| Basis::Measured.join(b));
                v.accuracy = Some(Arc::new(Recorded { acc, basis }));
            }
        }
        cx.scratch.note_warning(Warning {
            entity: Entity::Vertex(id),
            kind: WarningKind::RailEndMoved {
                on: [t.on.x, t.on.y, t.on.z].map(Mm::new),
                by: Mm::new(by),
            },
        });
    }
    let (out, noted) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    let changes = changes.then(noted, &out, |o| o);
    Ok(Some((out, changes)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::fmath;

    use super::*;

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
    /// The cylinder's radius, and the crease's place along it.
    const BIG: f64 = 20.0;
    const OUT: f64 = 3.0;

    /// The arc's height `t` out from where it is level.
    fn arc(t: f64) -> f64 {
        BIG - (BIG * BIG - t * t).sqrt()
    }

    /// A cylinder level at the origin and a plane through its line `OUT` out, of the unit normal
    /// `(-run, 0, rise)`.
    fn sides(run: f64, rise: f64) -> Sides {
        Sides {
            cylinder: (Point3::new(0.0, 0.0, BIG), Vec3::new(0.0, 1.0, 0.0), BIG),
            off: 0.0,
            plane: (Point3::new(OUT, 0.0, arc(OUT)), Vec3::new(-run, 0.0, rise)),
            edge: Z,
        }
    }

    /// The bound over the rail from the crease to `past` beyond it, no wider than a hair.
    fn over(s: &Sides, past: f64) -> Option<f64> {
        let at = Point3::new(OUT, 0.0, 0.0);
        let foot = Point3::new(OUT + past, 0.0, 0.0);
        s.parted(at, foot, Vec3::new(0.0, 1e-9, 0.0))
    }

    /// How far a plane of slope `k` is from the arc `past` beyond the crease.
    fn apart(k: f64, past: f64) -> f64 {
        (arc(OUT + past) - arc(OUT) - k * past).abs()
    }

    #[test]
    fn a_tip_is_bounded_by_its_rails_ends() {
        for (deg, past) in [
            (8.0_f64, 0.001),
            (-30.0, 1e-5),
            (8.627, 0.0075),
            (60.0, 1e-6),
        ] {
            let a = deg.to_radians();
            let s = sides(fmath::sin(a), fmath::cos(a));
            let (got, truth) = (over(&s, past).unwrap(), apart(fmath::tan(a), past));
            assert!(
                got >= truth && got <= 1.1 * truth + 1e-12,
                "{got} for {truth}"
            );
        }
    }

    /// An overrun of 5e-10 is no rounding: beside a plane that rises 2e-6 of its run it moves the
    /// end 0.00025, 25 times the resolution. Half that rise moves it twice as far.
    #[test]
    fn a_hair_past_a_steep_plane_is_far_along_the_edge() {
        for (rise, far) in [(2e-6, 2.5e-4), (1e-6, 5e-4)] {
            let got = over(&sides(1.0, rise), 5e-10).unwrap();
            assert!((got - far).abs() < 1e-6 * far.max(1.0), "{got} for {far}");
        }
        // a plane along the edge gives no bound
        assert_eq!(over(&sides(1.0, 0.0), 5e-10), None);
    }

    /// The overrun is read about the rail's foot, near and far out: a corner one double short of
    /// the foot at `2^22` and at `2^36` is run past, one at it is not told from it, one beyond is
    /// not reached. Near the origin a double is finer than the foot, told apart from 1e-13 on.
    #[test]
    fn an_overrun_is_told_wherever_the_body_stands() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let foot = foot([x * 3.0, y * 3.0], Z, [y, x], Some(3.0)).unwrap();
        for (far, by) in [(0.0, 1e-13), (4_194_304.0, 0.0), (68_719_476_736.0, 0.0)] {
            let at = Point3::new(far + 5.0, 5.0, 0.0);
            let stop: f64 = far + 8.0;
            for way in [1.0, -1.0] {
                let into = square(y, Z, x * way).unwrap();
                let of = |c: f64| past(at, foot, Point3::new(c, 5.0, 1.0), into);
                let (short, long) = ((stop - by).next_down(), (stop + by).next_up());
                let (short, long) = if way > 0.0 {
                    (short, long)
                } else {
                    (long, short)
                };
                assert!(of(short).lo > 0.0, "{far} {way}");
                assert!((of(short).hi - (stop - short).abs()).abs() < 3e-14, "{far}");
                let on = of(stop);
                assert!(
                    on.lo <= 0.0 && on.hi >= 0.0 && on.hi < 3e-14,
                    "{far} {on:?}"
                );
                assert!(of(long).hi < 0.0, "{far} {way}");
            }
        }
    }

    /// The resolution of a body of everyday size.
    const ZONE: f64 = 1e-5;

    /// Where a rail along `Z` stands to a corner `by` short of its foot, `far` out from the edge
    /// at the origin, and its overrun there.
    fn short_by(foot: [Ivl; 3], far: f64, corner: f64) -> (Stand, Ivl) {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let into = square(Vec3::new(0.0, 1.0, 0.0), Z, x).unwrap();
        let (at, corner) = (Point3::ORIGIN, Point3::new(corner, 0.0, 1.0));
        let over = past(at, foot, corner, into);
        (stand(over, (at + x * far, Z), corner, ZONE), over)
    }

    /// A foot `2^36` out is known to 4e-4 only, so an overrun of 1.5e-5 is not told from none:
    /// that is no rail at the corner, nor is one that is there. A foot 3 out is told.
    #[test]
    fn an_overrun_lost_in_a_wide_interval_is_not_let_go() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let r = 68_719_476_736.0_f64;
        let told = foot([x * r, y * r], Z, [y, x], Some(r)).unwrap();
        for corner in [r.next_down().next_down(), r] {
            let (stood, over) = short_by(told, r, corner);
            assert!(over.lo <= 0.0 && over.hi >= r - corner, "{over:?}");
            assert_eq!(stood, Stand::Untold);
        }
        let told = foot([x * 3.0, y * 3.0], Z, [y, x], Some(3.0)).unwrap();
        assert_eq!(short_by(told, 3.0, 3.0).0, Stand::At);
        assert_eq!(short_by(told, 3.0, 3.0 - 1e-12).0, Stand::Past);
        assert_eq!(short_by(told, 3.0, 3.0 + 1e-12).0, Stand::Short);
        // the rail as built is off the corner
        assert_eq!(short_by(told, 3.0 + 1e-7, 3.0).0, Stand::Untold);
    }

    /// A corner 1e9 along the rail and 4.4e-8 off its line, square to the way the overrun is
    /// measured: rounded, its way from the rail is all along it.
    #[test]
    fn a_corner_off_the_rails_line_is_not_at_it() {
        let (rail, d) = (Point3::new(3.0, 0.0, 0.0), Vec3::new(0.0, 0.6, 0.8));
        let corner = Point3::new(3.0, 6e8, 8e8);
        let to = corner - rail;
        assert_eq!((to - d * to.dot(d)).length(), 0.0);
        let over = Ivl::new(-1e-14, 1e-14);
        assert_eq!(stand(over, (rail, d), corner, ZONE), Stand::Untold);
        // near by it is on the line to the roundings
        let corner = Point3::new(3.0, 6.0, 8.0);
        assert_eq!(stand(over, (rail, d), corner, ZONE), Stand::At);
    }

    /// Faces near one plane, a sharp wedge or a flat one, either normal turned: the foot is told
    /// to the rounding of the angle, so an overrun of 1.1e-5 is one, and so is one of 5e-10.
    #[test]
    fn a_foot_between_faces_near_one_plane_is_told() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        for s in [2e-5_f64, 1e-4, 1e-3] {
            let c = (1.0 - s * s).sqrt();
            for (r, along) in [(1.5 * s, 1.0), (6.0 / s, -1.0)] {
                // the other face goes off at the angle whose sine is `s`, or at its supplement
                let far = if along > 0.0 {
                    r * (1.0 + c) / s
                } else {
                    r * s / (1.0 + c)
                };
                let feet = [x * far, Vec3::new(along * c, s, 0.0) * far];
                let other = Vec3::new(s, -along * c, 0.0);
                for normals in [[y, other], [-y, other], [y, -other]] {
                    let told = foot(feet, Z, normals, Some(r)).unwrap();
                    for by in [1.1e-5, 5e-10] {
                        let (stood, over) = short_by(told, far, far - by);
                        assert_eq!(stood, Stand::Past, "{s} {along} {by} {over:?}");
                        assert!((over.lo - by).abs() < 1e-10, "{s} {along} {by} {over:?}");
                        assert!((over.hi - by).abs() < 1e-10, "{s} {along} {by} {over:?}");
                    }
                    assert_eq!(short_by(told, far, far).0, Stand::At, "{s} {along}");
                }
            }
        }
    }

    /// On either side of a right angle, and at it, the foot is the radius over the tangent of
    /// half the angle between the feet, whichever way the stored normals face.
    #[test]
    fn a_foot_near_a_right_angle_is_on_its_own_side() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        for lean in [-0.6_f64, -1e-3, -1e-9, 0.0, 1e-9, 1e-3, 0.6] {
            // the other foot's direction, `lean` its cosine to the first
            let up = (1.0 - lean * lean).sqrt();
            let far = 3.0 * (1.0 + lean) / up;
            let feet = [x * far, Vec3::new(lean, up, 0.0) * far];
            let other = Vec3::new(up, -lean, 0.0);
            for normals in [[y, other], [-y, other], [y, -other], [-y, -other]] {
                let told = foot(feet, Z, normals, Some(3.0)).unwrap();
                let [a, b, c] = told;
                assert!((a.lo - far).abs() < 1e-14 * 8.0, "{lean} {a:?} {far}");
                assert!((a.hi - far).abs() < 1e-14 * 8.0, "{lean} {a:?} {far}");
                assert!(b.mag() < 1e-14 && c.mag() < 1e-14, "{lean} {told:?}");
            }
        }
    }

    /// A plane stored off the crease is that far away over its rise, at the crease already; an
    /// axis off the crease's direction moves the cylinder along it.
    #[test]
    fn what_the_stored_surfaces_are_off_is_paid() {
        let rise = 0.01_f64;
        let steep = sides((1.0 - rise * rise).sqrt(), rise);
        let near = over(&steep, 1e-9).unwrap();
        let off = Sides {
            plane: (steep.plane.0 + steep.plane.1 * 1e-7, steep.plane.1),
            ..steep
        };
        let got = over(&off, 1e-9).unwrap();
        assert!(got >= 1e-5 - 2e-7 && got > near, "{got}, {near}");
        let a = 8.627_f64.to_radians();
        let flat = sides(fmath::sin(a), fmath::cos(a));
        let turned = Sides {
            cylinder: (
                Point3::new(0.0, -100.0, BIG),
                Vec3::new(1e-6, 1.0, 0.0),
                BIG,
            ),
            ..flat
        };
        // 100 along the axis the cylinder stands 1e-4 across, at a slope of 0.15
        let got = over(&turned, 1e-6).unwrap();
        assert!((got - 1.52e-5).abs() < 1e-6, "{got}");
    }
}
