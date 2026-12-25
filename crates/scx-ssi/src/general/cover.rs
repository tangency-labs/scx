// Written for solidcorex. Apache-2.0.
//! Boxes of a surface's parameters proved to hold all of it about a point (row `PF7997`).
//!
//! [`ball_box`] sizes a box from the first partials at one point, doubled. That is no cover: on a
//! net whose parameters slow down beside the point, what lies within the reach runs on past the
//! box. A caller that proves something of every point within a reach takes its box from here.
//!
//! What is held is the sheet of the surface through the point. Another part of the surface that
//! comes back within the reach from farther off is not, and no caller may read it as held.

use core::f64::consts::FRAC_2_PI;

use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::touch_end::ball_box;

/// The parameters of a surface over a disc of a plane ([`chart_box`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Chart {
    /// The box the plane's coordinates are proved a chart over.
    pub(crate) over: Extent2d,
    /// The box in it that holds every point over the disc.
    pub(crate) holds: Extent2d,
}

/// How often a cover's box is widened: each time by what the slowest parameters met so far ask
/// for, so a surface whose parameters slow down a hundredfold over the reach is still held.
const WIDENED: usize = 6;

/// The box `u` and `v` to each side of `at`, rounded outward: each side is at least as far from
/// `at` as asked.
fn about(at: Point2, [u, v]: [f64; 2]) -> Option<Extent2d> {
    let (x, y) = (
        Ivl::from(at.x) + Ivl::new(-u, u),
        Ivl::from(at.y) + Ivl::new(-v, v),
    );
    Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
}

/// The box of the parameters of `s` about `uv` over the disc of radius `reach` about `s(uv)` in the
/// plane of the first two of `frame`: the sheet of the surface through `s(uv)`, continued past its
/// domain by its end pieces where the disc runs past it, has a point over every point of the disc,
/// one in the box, and it is in `holds`. `None` where no box is proved.
///
/// Over a box where the plane's coordinates `x` have a regular Jacobian, `(u, v)` follows a straight
/// way over the disc from `uv` at the rate `J^-1 x'`, so no parameter goes farther than `reach` times
/// the greatest size its row of `J^-1` has over the box. Where that is within the distance to each
/// side of the box as it is stored, the way cannot leave it. The first box is [`ball_box`]'s, twice
/// what the rates at `uv` give; where the parameters slow down on the way (a net squeezed tenfold
/// beside a touch, say) it is widened to what the rates over it ask for, and they are read again.
// perf: one enclosure of the first partials per box, one box unless the parameters slow down by half.
pub(crate) fn chart_box(
    s: &Surface,
    uv: Point2,
    reach: f64,
    [e1, e2, _]: [Vec3; 3],
) -> Option<Chart> {
    let iv = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (e1, e2, reach) = (iv(e1), iv(e2), Ivl::from(reach));
    let first = ball_box(s, uv, reach.hi)?;
    let mut half = [0.5 * first.x_length(), 0.5 * first.y_length()];
    for _ in 0..WIDENED {
        let over = about(uv, half)?;
        let j = s.jet1_over(over)?;
        let (a11, a12, a21, a22) = (j.su.dot(e1), j.su.dot(e2), j.sv.dot(e1), j.sv.dot(e2));
        let det = a11 * a22 - a12 * a21;
        if !(det.lo > 0.0 || det.hi < 0.0) {
            return None;
        }
        let far = |p: Ivl, q: Ivl| (((p / det).square() + (q / det).square()).sqrt() * reach).hi;
        let need = [far(a22, a21), far(a12, a11)];
        // the lesser of the distances from `at` to the two sides, rounded down
        let room = |at: f64, lo: f64, hi: f64| {
            let at = Ivl::from(at);
            (at - Ivl::from(lo)).lo.min((Ivl::from(hi) - at).lo)
        };
        if need[0] <= room(uv.x, over.x_min(), over.x_max())
            && need[1] <= room(uv.y, over.y_min(), over.y_max())
        {
            let holds = about(uv, need)?;
            return Some(Chart { over, holds });
        }
        half = [half[0].max(1.125 * need[0]), half[1].max(1.125 * need[1])];
    }
    None
}

/// How often a side of a box is halved to show it past the ball ([`ball_cover`]).
const SIDE_HALVINGS: u32 = 7;

/// A box of the parameters of `s` that holds every point of it joined to `s(uv)` by a way on the
/// surface within `reach` of `s(uv)`, the way's parameters all in `own` where one is given (a face's
/// own box) and in the surface's domain. `None` where none is proved. The ball may be taken about the
/// surface's own point at `uv` or about `s.point(uv)`, its rounding: [`image_slack`] is added to the
/// reach, or the closed form keeps a part of the reach for it, so both are held.
///
/// A connected curve on the surface that stays in the ball and has one point's parameters in the box
/// has them all there: it leaves the box over no side.
///
/// Such a way starts in the box, so it leaves it over one of its sides only. Each side is proved
/// farther than `reach` from `s(uv)`, by enclosures of the surface over parts of it, but for one where
/// `own` or the domain ends, which the way does not pass, and the two of a direction the box spans a
/// whole period of. No chart is asked for: a surface that folds in the box is held too. The first box
/// is [`ball_box`]'s, whose sides are about twice the reach away; a side not proved past the ball is
/// moved out to twice as far from `uv`, and the sides are read again.
///
/// On a plane and a cylinder the first box is shown to hold the ball in closed form ([`plain`]).
// perf: none on a plane or a cylinder; elsewhere some eight to sixteen enclosures of the surface over
// a part of a side, for each side.
#[must_use]
pub fn ball_cover(s: &Surface, uv: Point2, reach: f64, own: Option<Extent2d>) -> Option<Extent2d> {
    let at = s.point(uv);
    let first = ball_box(s, uv, reach)?;
    let d = s.domain();
    let ends = |d: ParamDomain, own: Option<(f64, f64)>| {
        let (lo, hi) = own.unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
        match d {
            ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
            ParamDomain::AtLeast { from, .. } => (lo.max(from), hi),
            ParamDomain::AtMost { to, .. } => (lo, hi.min(to)),
            _ => (lo, hi),
        }
    };
    let ends_u = ends(d.u, own.map(|w| (w.x_min(), w.x_max())));
    let ends_v = ends(d.v, own.map(|w| (w.y_min(), w.y_max())));
    let round = |d: ParamDomain, lo: f64, hi: f64| d.period().is_some_and(|p| hi - lo > p);
    // how far each side is from `uv`: low and high along u, then along v
    let mut far = [
        uv.x - first.x_min(),
        first.x_max() - uv.x,
        uv.y - first.y_min(),
        first.y_max() - uv.y,
    ];
    let within = |[a, b, c, e]: [f64; 4]| {
        let (u0, u1) = ((uv.x - a).max(ends_u.0), (uv.x + b).min(ends_u.1));
        let (v0, v1) = ((uv.y - c).max(ends_v.0), (uv.y + e).min(ends_v.1));
        Extent2d::from_bounds(u0, v0, u1, v1)
    };
    let cut = within(far)?;
    let open = [
        cut.x_min() > ends_u.0,
        cut.x_max() < ends_u.1,
        cut.y_min() > ends_v.0,
        cut.y_max() < ends_v.1,
    ];
    if plain(s, uv, at, reach, cut, open) {
        return Some(cut);
    }
    let reach = (reach + image_slack(s, uv)?) * (1.0 + gamma(2));
    for _ in 0..=WIDENED {
        let bx = within(far)?;
        let (u0, u1, v0, v1) = (bx.x_min(), bx.x_max(), bx.y_min(), bx.y_max());
        let (all_u, all_v) = (round(d.u, u0, u1), round(d.v, v0, v1));
        let past = |a: [f64; 2], b: [f64; 2]| past(s, (a, b), at, reach);
        let clear = [
            all_u || u0 <= ends_u.0 || past([u0, v0], [u0, v1]),
            all_u || u1 >= ends_u.1 || past([u1, v0], [u1, v1]),
            all_v || v0 <= ends_v.0 || past([u0, v0], [u1, v0]),
            all_v || v1 >= ends_v.1 || past([u0, v1], [u1, v1]),
        ];
        if clear == [true; 4] {
            return Some(bx);
        }
        for (f, clear) in far.iter_mut().zip(clear) {
            if !clear {
                *f *= 2.0;
            }
        }
    }
    None
}

/// How far the surface's own point at `uv` may stand from `s.point(uv)`, which is rounded: the farthest
/// of its enclosure there. A ball of `reach` about the one lies in the ball of `reach` and this about
/// the other. `None` where the point has no enclosure.
#[must_use]
pub fn image_slack(s: &Surface, uv: Point2) -> Option<f64> {
    let far = s
        .box_over(Extent2d::from_point(uv)?)?
        .max_distance_to_point(s.point(uv));
    let far = far * (1.0 + gamma(8));
    far.is_finite().then_some(far)
}

/// Whether the sides of the box `bx` about `uv` that `open` names (low and high along `u`, then along
/// `v`) are past the ball of `reach` about `at`, the point at `uv`, by the kind's closed form; false
/// for every other kind. A side not open is one no way passes.
///
/// On a plane a side is as far from the point as its parameter is. On a cylinder of radius `r` so are
/// the sides across the axis; a side along it, an arc `h` of `u` away, is `2 r sin(h / 2 r) >= 2 h / pi`
/// away for `h` up to half the turn, and is not told past that; a box longer than the turn as it is
/// here, cut to the caller's, needs neither. [`ball_box`]'s sides stand twice the reach away by the
/// parameters, so `4 / pi` of it at least.
fn plain(s: &Surface, uv: Point2, at: Point3, reach: f64, bx: Extent2d, open: [bool; 4]) -> bool {
    let (turn, size) = match s {
        Surface::Plane(p) => (None, p.frame().origin().to_vec().length()),
        Surface::Cylinder(c) => {
            let Some(turn) = s.domain().u.period() else {
                return false;
            };
            let origin = c.frame().origin().to_vec().length();
            (Some(turn), origin + c.radius().mm())
        }
        _ => return false,
    };
    // The distances are from the surface's own point. An eighth of the reach is left for `at`, which is
    // rounded, for the box's sides and for the frame's axes.
    let least = 1.125 * reach;
    let along_u = |h: f64| turn.map_or(h >= least, |p| h <= 0.5 * p && FRAC_2_PI * h >= least);
    let round = turn.is_some_and(|p| bx.x_length() > p);
    let [a, b, c, d] = open;
    gamma(32) * (size + uv.x.abs() + uv.y.abs() + at.to_vec().length() + reach) < 0.0625 * reach
        && (round || (!a || along_u(uv.x - bx.x_min())) && (!b || along_u(bx.x_max() - uv.x)))
        && (!c || uv.y - bx.y_min() >= least)
        && (!d || bx.y_max() - uv.y >= least)
}

/// Whether the surface over the side from `a` to `b` is proved farther than `reach` from `at`, by its
/// enclosures over the side halved [`SIDE_HALVINGS`] times at most.
fn past(s: &Surface, (a, b): ([f64; 2], [f64; 2]), at: Point3, reach: f64) -> bool {
    // the least distance of `at` from the numbers `lo..=hi` of one coordinate, rounded down
    let off = |x: f64, lo: f64, hi: f64| {
        let x = Ivl::from(x);
        Ivl::from((Ivl::from(lo) - x).lo.max((x - Ivl::from(hi)).lo).max(0.0))
    };
    let mut left = vec![(a, b, 0_u32)];
    while let Some((a, b, depth)) = left.pop() {
        let clear = Extent2d::from_bounds(a[0], a[1], b[0], b[1])
            .and_then(|part| s.box_over(part))
            .is_some_and(|img| {
                let x = off(at.x, img.x_min(), img.x_max());
                let y = off(at.y, img.y_min(), img.y_max());
                let z = off(at.z, img.z_min(), img.z_max());
                (x.square() + y.square() + z.square()).lo > Ivl::from(reach).square().hi
            });
        if clear {
            continue;
        }
        let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        // a side with a point in the ball is not past it, however finely it is read
        if depth == SIDE_HALVINGS || s.point(Point2::new(m[0], m[1])).distance(at) <= reach {
            return false;
        }
        left.extend([(a, m, depth + 1), (m, b, depth + 1)]);
    }
    true
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cylinder, Plane};
    use scx_testkit::data::slowed_net;

    use super::super::{crossing_reach, height_hessian};
    use super::*;

    const FRAME: [Vec3; 3] = [Vec3::X, Vec3::Y, Vec3::Z];

    /// [`slowed_net`] as a surface.
    fn slowed(even: f64, z: impl Fn(f64) -> f64) -> Surface {
        let net = slowed_net(even, z);
        let points = Net::new(net.points.len() / 2, 2, net.points).unwrap();
        let us = KnotVector::new(3, net.knots_u).unwrap();
        let vs = KnotVector::new(1, net.knots_v).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, points, None).unwrap()))
    }

    /// The box of a disc is rounded outward: where a unit of the parameters is some ulps only, the
    /// sum of the middle and the reach falls short of it (t2 1246I).
    #[test]
    fn a_chart_s_box_is_rounded_outward() {
        let at = 1.5 * scx_num::fmath::powi(2.0, 40);
        let ulp = at.next_up() - at;
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let reach = 1.125 * ulp;
        let chart = chart_box(&plane, Point2::new(at, 0.0), reach, FRAME).unwrap();
        for b in [chart.over, chart.holds] {
            assert!(b.x_max() - at >= reach, "{b:?}");
            assert!(at - b.x_min() >= reach, "{b:?}");
        }
        assert!(at + reach - at < reach);
    }

    /// The height's bend over a disc holds a ridge past the box the partials at the middle ask for,
    /// where the net's parameters slow down on the way to it.
    #[test]
    fn a_ridge_past_where_the_parameters_slow_down_is_in_the_bend() {
        let foot = Point2::new(0.0, 0.0);
        let ridged = slowed(5.0, |x| if (6.0..6.4).contains(&x) { 0.01 } else { 0.0 });
        let top = ridged.point(Point2::new(17.0, 0.0));
        assert!(top.z > 0.009 && top.x < 6.3, "{top:?}");
        // the partials at the middle ask for 13, where x is 5.8 only
        let reach = 6.5;
        assert!(ball_box(&ridged, foot, reach).unwrap().x_max() <= 13.0);
        let chart = chart_box(&ridged, foot, reach, FRAME).unwrap();
        assert!(chart.holds.x_max() >= 20.0, "{chart:?}");
        // from no height and no slope, a height `h` at `x` takes a bend of `2 h / x^2`
        let h = height_hessian(&ridged, foot, reach, FRAME);
        let bends = |h: [Ivl; 3]| h[0].hi * top.x * top.x >= 2.0 * top.z;
        assert!(h.is_none_or(bends), "{h:?}");
    }

    /// A ball's box holds what is joined to its middle past the box the partials there ask for, ends
    /// where the caller's does, and on a cylinder thinner than the ball spans the whole turn.
    #[test]
    fn a_ball_s_box_holds_what_is_joined_to_its_middle() {
        let foot = Point2::new(0.0, 0.0);
        let net = slowed(5.0, |_| 0.0);
        // x is 6.5 at u = 20
        let bx = ball_cover(&net, foot, 6.5, None).unwrap();
        assert!(bx.x_min() < -20.0 && bx.x_max() > 20.0, "{bx:?}");
        assert!(bx.y_min() < -6.5 && bx.y_max() > 6.5, "{bx:?}");
        let own = Extent2d::from_bounds(-3.0, -40.0, 40.0, 2.0).unwrap();
        let bx = ball_cover(&net, foot, 6.5, Some(own)).unwrap();
        assert_eq!((bx.x_min(), bx.y_max()), (-3.0, 2.0));
        assert!(bx.x_max() > 20.0 && bx.y_min() < -6.5, "{bx:?}");
        let thin = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let bx = ball_cover(&Surface::Cylinder(thin), foot, 3.0, None).unwrap();
        assert!(bx.x_length() > core::f64::consts::TAU, "{bx:?}");
    }

    /// The closed form on a plane and a cylinder claims a box only where its sides, sampled, are past
    /// the ball: from balls far thinner than the wall to wider ones, near the origin and far from it.
    #[test]
    fn a_plain_wall_s_box_is_past_the_ball_by_its_closed_form() {
        let mut held = 0;
        for shift in [0.0, 1e3, 1e9] {
            let frame = Frame::new(Point3::new(shift, -shift, shift), Vec3::Z, Vec3::X).unwrap();
            let round = Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
            for s in [Surface::Plane(Plane::new(frame)), Surface::Cylinder(round)] {
                for reach in [1e-9, 1e-3, 1.0, 2.0, 3.0, 3.9] {
                    let uv = Point2::new(0.7, -5.0);
                    let at = s.point(uv);
                    let bx = ball_box(&s, uv, reach).unwrap();
                    let (u0, u1, v0, v1) = (bx.x_min(), bx.x_max(), bx.y_min(), bx.y_max());
                    if !plain(&s, uv, at, reach, bx, [true; 4]) {
                        assert!(
                            shift > 0.0 && reach < 1e-2 || reach > 3.0,
                            "{reach} {shift}"
                        );
                        continue;
                    }
                    held += 1;
                    let turned = s.domain().u.period().is_some_and(|p| u1 - u0 > p);
                    for i in 0..=64 {
                        let t = f64::from(i) / 64.0;
                        let (u, v) = (u0 + (u1 - u0) * t, v0 + (v1 - v0) * t);
                        for (x, y) in [(u, v0), (u, v1)] {
                            assert!(s.point(Point2::new(x, y)).distance(at) > reach);
                        }
                        for (x, y) in [(u0, v), (u1, v)] {
                            assert!(turned || s.point(Point2::new(x, y)).distance(at) > reach);
                        }
                    }
                }
            }
        }
        assert!(held >= 20, "{held}");
        // half the box is not past the ball
        let s = Surface::Plane(Plane::new(Frame::WORLD));
        let o = Point2::new(0.0, 0.0);
        let half = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        assert!(!plain(&s, o, s.point(o), 1.0, half, [true; 4]));
    }

    /// A box that spans the whole turn until the caller's box cuts it is no whole turn: what is left
    /// of the cylinder in the ball, on past half the turn, is held (t2 1255E).
    #[test]
    fn a_cylinder_s_box_cut_on_one_side_holds_the_arc_past_half_the_turn() {
        let unit = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let s = Surface::Cylinder(unit);
        let foot = Point2::new(0.0, 0.0);
        let at = s.point(foot);
        // past the diameter all of the arc is in the ball; just under it, all but by the far point
        for reach in [2.1, 1.999, 1.9] {
            for (lo, hi) in [(0.0, 6.0), (-6.0, 0.0)] {
                let own = Extent2d::from_bounds(lo, -5.0, hi, 5.0).unwrap();
                let bx = ball_cover(&s, foot, reach, Some(own)).unwrap();
                // the arc joined to the foot within the ball, by samples
                let away = hi + lo;
                let mut seen = 0;
                for i in 0..=600 {
                    let u = away * f64::from(i) / 600.0;
                    if s.point(Point2::new(u, 0.0)).distance(at) > reach {
                        break;
                    }
                    seen = i;
                    assert!(bx.x_min() <= u && u <= bx.x_max(), "{reach} {u} {bx:?}");
                }
                assert_eq!(seen == 600, reach > 2.0, "{reach} {seen}");
            }
        }
    }

    /// The ball about the surface's own point is held with the one about its rounding, which stands
    /// off it by a few units in the last place.
    #[test]
    fn a_ball_s_box_allows_for_the_rounding_of_its_middle() {
        let far = Frame::new(Point3::new(1e9, 1e9, 1e9), Vec3::Z, Vec3::X).unwrap();
        let round = Cylinder::new(far, Length::from_mm(3.0), Sense::Forward).unwrap();
        for s in [Surface::Cylinder(round), Surface::Plane(Plane::new(far))] {
            let slack = image_slack(&s, Point2::new(0.7, 0.3)).unwrap();
            assert!(slack > 0.0 && slack < 1e-5, "{slack}");
        }
        let slack = image_slack(&slowed(5.0, |_| 0.0), Point2::new(17.0, 0.3)).unwrap();
        assert!(slack < 1e-12, "{slack}");
    }

    /// Two walls touch at the middle, one bent away from the other until that one follows it, past
    /// the box the partials at the middle ask for: the strip they stand within a gap over runs on,
    /// and is not ended by the bend at the middle.
    #[test]
    fn a_strip_past_where_the_parameters_slow_down_is_not_ended() {
        let foot = Point2::new(0.0, 0.0);
        // the bent wall: `z = x^2 / 20`
        let xs = KnotVector::new(2, vec![-60.0, -60.0, -60.0, 60.0, 60.0, 60.0]).unwrap();
        let ys = KnotVector::new(1, vec![-60.0, -60.0, 60.0, 60.0]).unwrap();
        let points = [(-60.0, 180.0), (0.0, -180.0), (60.0, 180.0)]
            .iter()
            .flat_map(|&(x, z)| [-60.0, 60.0].map(|y| [x, y, z]))
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let bent = Surface::Nurbs(Arc::new(NurbsSurface::new(xs, ys, net, None).unwrap()));
        assert!((bent.point(Point2::new(10.0, 0.0)).z - 5.0).abs() < 1e-12);
        let gap = 5.0;
        let read = |wall: &Surface| crossing_reach([wall, &bent], [foot; 2], Vec3::Y, gap);
        // over a flat wall the strip ends where `x^2 / 20` is the gap
        let flat = read(&Surface::Plane(Plane::new(Frame::WORLD))).unwrap();
        assert!((flat - 10.0).abs() < 1e-6, "{flat}");
        // the other follows from x = 8 on, 3.2 under it: they stand within the gap at 11 still
        let follows = slowed(4.0, |x| (x * x / 20.0 - 3.2).max(0.0));
        let at = follows.point(Point2::new(74.0, 0.0));
        assert!((at.x - 11.0).abs() < 1e-9, "{at:?}");
        assert!((at.x * at.x / 20.0 - at.z).abs() < gap, "{at:?}");
        let w = read(&follows);
        assert!(w.is_none_or(|w| w >= 11.0), "{w:?}");
    }
}
