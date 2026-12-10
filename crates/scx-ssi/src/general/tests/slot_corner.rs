// Written for solidcorex. Apache-2.0.
//! The offset walls of a slot-to-circle loft at its corner ruling (row PF2542, `shell_slot_loft`
//! shelled 1 inward on PF2409's extension): the slot's line and arc walls are tangent along the
//! bottom of the ruling, so their offsets touch there, and the section of the offsets continued
//! below the open bottom runs through that touch. The walls and the extents the shell's replace
//! asks are read from `pf2542_slot.txt` (an `extent` line, then the format of `pf2415_wall.txt`,
//! for each wall).

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_surface::Surface;

use scx_num::vector3d::Point3;

use super::super::touch_end::{Contact, Hairpin, TouchEnd, arms, clear, covered, touch_end};
use super::super::{Traced, intersect};
use super::node_join::wall;
use crate::SsiError;

/// The two walls and their extents.
fn walls() -> [(Surface, Extent2d); 2] {
    walls_of(include_str!("pf2542_slot.txt"))
}

/// The two walls and their extents read from `text`.
fn walls_of(text: &str) -> [(Surface, Extent2d); 2] {
    let mut parts = text.split("extent ").filter(|p| !p.trim().is_empty());
    let mut one = || {
        let p = parts.next().unwrap_or_else(|| panic!("a wall"));
        let (head, rest) = p
            .split_once('\n')
            .unwrap_or_else(|| panic!("a wall's text"));
        let e: Vec<f64> = head
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        let [u0, v0, u1, v1] = e[..] else {
            panic!("extent {head}")
        };
        let ex = Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or_else(|| panic!("extent {e:?}"));
        (wall(rest), ex)
    };
    [one(), one()]
}

/// The pair as the shell's replace asks it.
fn pair() -> Result<Traced, SsiError> {
    pair_of(walls())
}

/// The pair `walls` as the shell's replace asks it.
fn pair_of([(a, ae), (b, be)]: [(Surface, Extent2d); 2]) -> Result<Traced, SsiError> {
    let res = Resolution::DEFAULT;
    let within = Length::from_mm(res.approx().mm() * 0.25);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &a,
        &ae,
        &b,
        &be,
        [Accuracy::ZERO; 2],
        res,
        within,
        &mut budget,
        &stop,
    )
}

/// The pin's node: the walls' bottom corners, where both offsets touch (the base walls'
/// tangent corner moved along their one normal).
const NODE: [f64; 3] = [-20.000_002, -9.047_885, -0.305_741];

/// The distance from `b`'s curve to `q`: the nearest of `4096` points along it, refined
/// by golden section between its neighbours (the distance is unimodal there).
fn distance(b: &super::super::Branch, q: Point3) -> f64 {
    let d = b.curve.domain();
    let (lo, hi) = (d.min(), d.max());
    let n = 4096_u32;
    let at = |s: f64| {
        b.curve
            .point(s.clamp(lo, hi), scx_nurbs::Approach::Above)
            .map_or(f64::INFINITY, |p| (point(p) - q).length())
    };
    let step = (hi - lo) / f64::from(n);
    let i = (0..=n)
        .map(|i| (i, at(lo + step * f64::from(i))))
        .fold((0, f64::INFINITY), |b, x| if x.1 < b.1 { x } else { b })
        .0;
    let (mut x0, mut x1) = (
        lo + step * (f64::from(i) - 1.0),
        lo + step * (f64::from(i) + 1.0),
    );
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..100 {
        let (c, e) = (x1 - g * (x1 - x0), x0 + g * (x1 - x0));
        if at(c) < at(e) {
            x1 = e;
        } else {
            x0 = c;
        }
    }
    at(0.5 * (x0 + x1))
}

/// The ends of `b` within `r` of `at`.
fn ends_at(b: &super::super::Branch, at: Point3, r: f64) -> usize {
    let d = b.curve.domain();
    [
        (d.min(), scx_nurbs::Approach::Above),
        (d.max(), scx_nurbs::Approach::Below),
    ]
    .iter()
    .filter_map(|&(s, side)| b.curve.point(s, side).ok())
    .filter(|&p| (point(p) - at).length() <= r)
    .count()
}

/// The walls' height difference about the node, read from the walls themselves (Newton on
/// the one-sided jets, [`height`]) over the plane of the line wall's normal there: `f(r,
/// theta)` at radius `r` from the corners' middle and angle `theta` from the line wall's
/// `u` direction toward `n x u`. With the frame's origin and the unit vectors.
struct Heights {
    a: Surface,
    b: Surface,
    ca: scx_num::vector2d::Point2,
    cb: scx_num::vector2d::Point2,
    p0: Point3,
    e1: scx_num::vector3d::Vec3,
    e2: scx_num::vector3d::Vec3,
    n: scx_num::vector3d::Vec3,
}

impl Heights {
    fn new() -> Self {
        use scx_num::vector2d::Point2;
        let [(a, _), (b, _)] = walls();
        Self::of(a, b, [Point2::new(0.0, 0.0), Point2::new(4.0, 0.0)])
    }

    /// The walls `a` and `b` about their corners `ca` and `cb`.
    fn of(a: Surface, b: Surface, [ca, cb]: [scx_num::vector2d::Point2; 2]) -> Self {
        let p0 = a.point(ca) + (b.point(cb) - a.point(ca)) * 0.5;
        let j = a.jet::<1>(ca, [scx_nurbs::Approach::Above; 2]);
        let su = j.get(1, 0).unwrap_or_else(|| panic!("a u partial"));
        let e1 = scx_num::vector3d::Vec3::from(su.normalized().unwrap_or_else(|| panic!("unit")));
        let n = a
            .normal(ca, [scx_nurbs::Approach::Above; 2])
            .unwrap_or_else(|| panic!("a normal"))
            .as_vec();
        let e2 = n.cross(e1);
        Self {
            a,
            b,
            ca,
            cb,
            p0,
            e1,
            e2,
            n,
        }
    }

    fn at(&self, r: f64, th: f64) -> Point3 {
        self.p0 + (self.e1 * cos(th) + self.e2 * sin(th)) * r
    }

    fn f(&self, r: f64, th: f64) -> f64 {
        let q = self.at(r, th);
        height(&self.a, self.ca, q, self.n) - height(&self.b, self.cb, q, self.n)
    }

    /// The least `f` at radius `r` over the angles `30` to `90` degrees (about the corner
    /// ruling, `59.7` degrees), by golden section: its angle and value.
    fn least(&self, r: f64) -> (f64, f64) {
        let (mut x0, mut x1) = (30.0_f64.to_radians(), 90.0_f64.to_radians());
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (c, d) = (x1 - g * (x1 - x0), x0 + g * (x1 - x0));
            if self.f(r, c) < self.f(r, d) {
                x1 = d;
            } else {
                x0 = c;
            }
        }
        let t = 0.5 * (x0 + x1);
        (t, self.f(r, t))
    }

    /// The radius where the least `f` about the ruling first reaches zero (bisection between
    /// `1e-2` and `5e-2`): the hairpin where the two upward strands meet, its angle and point.
    fn turn(&self) -> (f64, f64, Point3) {
        let (mut lo, mut hi) = (1e-2, 5e-2);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self.least(mid).1 > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (t, _) = self.least(lo);
        (lo, t, self.at(lo, t))
    }
}

/// The truth about the node (row PF2550), from the walls alone: along the corner ruling
/// upward the walls stay within about `2.3e-8` of each other, `f` positive (the one-sided
/// slope term, about `4e-6`, against the quadratic parting, about `-1.8e-4 r^2`), out to
/// `r* = 0.0219`, where the two upward strands (`4.5` degrees apart at `r = 0.05`) meet in a
/// hairpin of radius of curvature about `2.7e-5` (`a / 2c` from `f`'s slope `a` along the
/// ruling there and its curvature `c` across it). On every ring about the node within `r*`,
/// `f` changes sign twice only: two arcs reach the node (the bottom rim along the line
/// wall, at `0` degrees, and the ruling below, at `237`), and the upward pair does not.
#[test]
fn the_upward_strands_turn_back_short_of_the_node() {
    let h = Heights::new();
    for r in [1e-3, 3e-3, 1e-2, 1.6e-2, 2e-2] {
        let (_, m) = h.least(r);
        assert!(m > 0.0 && m < 3e-8, "r {r:e}: least f {m:e}");
        let mut changes = 0;
        let ring = 7200;
        let mut last = h.f(r, 0.0);
        for i in 1..=ring {
            let th = core::f64::consts::TAU * f64::from(i) / f64::from(ring);
            let x = h.f(r, th);
            if (x < 0.0) != (last < 0.0) {
                changes += 1;
            }
            last = x;
        }
        assert_eq!(changes, 2, "r {r:e}");
    }
    assert!(h.least(5e-2).1 < 0.0);
    let (r, th, _) = h.turn();
    assert!((r - 0.0219).abs() < 2e-4, "r* {r:e}");
    assert!(
        (th.to_degrees() - 59.68).abs() < 0.05,
        "{}",
        th.to_degrees()
    );
    // The radius of curvature at the hairpin: f ~ -a s + c w^2 about it.
    let ds = 1e-4;
    let a = (h.f(r - ds, th) - h.f(r + ds, th)) / (2.0 * ds);
    let w = 2e-4;
    let c = (h.f(r, th + w / r) + h.f(r, th - w / r) - 2.0 * h.f(r, th)) / (2.0 * w * w);
    let radius = a / (2.0 * c);
    assert!(
        radius > 2e-5 && radius < 4e-5,
        "a {a:e} c {c:e} radius {radius:e}"
    );
}

/// The pin (ba1011fe0d, `global_surface_intersect`, both orders, tolerance `1e-6` and
/// `1e-5`) answers seven curves, but joins them about the node at points the tolerance
/// and order move (a junction `6.5e-3` up the ruling at `1e-6`, `1.1e-2` at `1e-5`, ends
/// `2.6e-4` from the node in the other order). The truth
/// ([`the_upward_strands_turn_back_short_of_the_node`]) is two arcs at the node, the bottom
/// rim along the line wall and the corner ruling's line below the bottom, and one curve up
/// the corner ruling to the top (`Crossing`) that turns back in a hairpin `0.022` above the
/// node into the lens crossing up to the arc wall's extent. Row PF2550: this test asserted
/// four arcs at the node before; the two upward ones do not reach it, a deliberate change.
#[test]
fn the_offset_walls_meet_through_their_touch_below_the_bottom() {
    let t = pair().unwrap_or_else(|e| panic!("refused: {e:?}"));
    let node = point(NODE);
    let at_node: usize = t.branches.iter().map(|b| ends_at(b, node, 1e-5)).sum();
    assert_eq!(at_node, 2, "{} branches", t.branches.len());
    let (_, _, turn) = Heights::new().turn();
    let through: Vec<_> = t
        .branches
        .iter()
        .filter(|b| distance(b, turn) <= 1e-5)
        .collect();
    assert_eq!(through.len(), 1, "{} branches", t.branches.len());
    let u = through[0];
    assert_eq!(ends_at(u, node, 1e-2), 0);
    assert_eq!(ends_at(u, point(TOP), 1e-5), 1);
    let nearest = distance(u, node);
    assert!(nearest > 0.02, "{nearest:e}");
    // The branch ends at the top corner, not walked on past it: nothing sampled (row PF2533).
    assert_eq!(t.owed, None);
}

/// The same slot's other corner, at `x = +20` (`pf2567_slot_mirror.txt`: the line wall and
/// the other arc wall, as the shell's replace asks them at edge 5). There the survey meets the
/// refusal `0.036` down the ruling (the mirror of [`RULING`]) before the corner node, where
/// at `x = -20` it meets the node first; the corner, found from the knots and proved where the
/// refusal is met, covers it all the same (row PF2567). Both operand orders give the answer at
/// `x = -20`, mirrored: two arcs at the node, one branch through the hairpin to the top touch.
#[test]
fn the_other_corner_meets_the_same_way_whichever_square_the_survey_meets_first() {
    let mirror = |[x, y, z]: [f64; 3]| point([-x, y, z]);
    let (_, _, turn) = Heights::new().turn();
    let turn = Point3::new(-turn.x, turn.y, turn.z);
    let [a, b] = walls_of(include_str!("pf2567_slot_mirror.txt"));
    let mut counts = Vec::new();
    for walls in [[a.clone(), b.clone()], [b, a]] {
        let t = pair_of(walls).unwrap_or_else(|e| panic!("refused: {e:?}"));
        let at_node: usize = t
            .branches
            .iter()
            .map(|b| ends_at(b, mirror(NODE), 1e-5))
            .sum();
        assert_eq!(at_node, 2, "{} branches", t.branches.len());
        let through: Vec<_> = t
            .branches
            .iter()
            .filter(|b| distance(b, turn) <= 1e-5)
            .collect();
        assert_eq!(through.len(), 1, "{} branches", t.branches.len());
        assert_eq!(ends_at(through[0], mirror(TOP), 1e-5), 1);
        counts.push(t.branches.len());
    }
    assert_eq!(counts[0], counts[1], "branches in each order");
}

/// The slot's `+y` wall pair at `x = -20` (`pf2568_slot_plus_y.txt`, as the shell's replace
/// asks it at edge 11): the slot test's pair mirrored in `y`. The survey's square there has its
/// middle `8.6e-5` from the top corner, past the knots' test of the square (its size and the
/// resolution), and finds the touch from the feet with a reach (`3.6e-3`) that holds the corner:
/// that touch is the corner pair, `(3, 1)` on both nets, as the corner's own square gives (row
/// PF2568). With it the pair meets as the slot test's does, mirrored: two arcs at
/// the bottom node, one branch through the hairpin to the top touch.
#[test]
fn a_touch_found_from_the_feet_beside_a_corner_is_that_corner() {
    use scx_num::vector2d::Point2;
    let [(a, ae), (b, be)] = walls_of(include_str!("pf2568_slot_plus_y.txt"));
    let res = Resolution::DEFAULT.zone().mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let beside = Point3::new(
        -6.428_865_014_968_822,
        3.214_520_955_599_863,
        19.416_719_561_342_322,
    );
    let (end, contact) = touch_end(
        [&a, &b],
        [&ae, &be],
        beside,
        3.5e-3,
        res,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .unwrap_or_else(|| panic!("no touch"));
    assert_eq!(end.uv, [Point2::new(3.0, 1.0), Point2::new(3.0, 1.0)]);
    assert_eq!(contact, Contact::Crossing);
    let mirror = |[x, y, z]: [f64; 3]| point([x, -y, z]);
    let t = pair_of([(a, ae), (b, be)]).unwrap_or_else(|e| panic!("refused: {e:?}"));
    let at_node: usize = t
        .branches
        .iter()
        .map(|b| ends_at(b, mirror(NODE), 1e-5))
        .sum();
    assert_eq!(at_node, 2, "{} branches", t.branches.len());
    let (_, _, turn) = Heights::new().turn();
    let turn = Point3::new(turn.x, -turn.y, turn.z);
    let through: Vec<_> = t
        .branches
        .iter()
        .filter(|b| distance(b, turn) <= 1e-5)
        .collect();
    assert_eq!(through.len(), 1, "{} branches", t.branches.len());
    assert_eq!(ends_at(through[0], mirror(TOP), 1e-5), 1);
}

/// The top corner of the walls of PF2409's shell of the slot loft at `t = 2`
/// (`pf2533_slot_t2.txt`, the `x = -20` corner as the shell's replace asks it), uv `(0, 1)`
/// and `(4, 1)`.
const T2: [f64; 3] = [-5.702_347_36, -2.851_173_68, 18.833_495_02];

/// The node bound's reach cap at [`T2`] (`node_reach`'s, the march's coincidence there).
const T2_CAP: f64 = 1.37e-2;

/// The top corner at `t = 2` (row PF2533) has four arms; about it the walls' height
/// difference is `f ~ L r + Q r^2 / 2` per sector, the first-order term `L` from the
/// one-sided normals (about `1e-5`). The wedges `clear` proves from the arms into their lobes
/// hold no curve point between their radii: read from the walls themselves (Newton on the
/// one-sided jets), `f` keeps one sign there on every ring. Between the arms at `219` and
/// `250` degrees the strands meet in a hairpin about `1.5e-3` from the corner (four sign
/// changes on the ring at `2e-3`, two at `1e-3`), inside the wedge proved from the first.
#[test]
fn the_top_corner_s_clear_wedges_hold_no_curve_point() {
    use scx_num::vector2d::Point2;
    let [(a, ae), (b, be)] = walls_of(include_str!("pf2533_slot_t2.txt"));
    let res = Resolution::DEFAULT.zone().mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (end, contact) = touch_end(
        [&a, &b],
        [&ae, &be],
        point(T2),
        1e-5,
        res,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .unwrap_or_else(|| panic!("no touch"));
    assert_eq!(end.uv, [Point2::new(0.0, 1.0), Point2::new(4.0, 1.0)]);
    assert_eq!(contact, Contact::Crossing);
    assert_eq!(arms([&a, &b], &end).len(), 4);
    let wedges = clear([&a, &b], &end, T2_CAP, res);
    let h = Heights::of(a, b, end.uv);
    let dir = |th: f64| h.e1 * cos(th) + h.e2 * sin(th);
    let ring = 3600;
    let mut tested = 0;
    for w in &wedges {
        assert!(w.within < 1e-5 && w.far > w.within, "{w:?}");
        for k in 0..=8 {
            let r = w.within.max(1e-6)
                * scx_num::fmath::powf(w.far / w.within.max(1e-6), f64::from(k) / 8.0);
            let mut signs = (false, false);
            for i in 0..ring {
                let th = core::f64::consts::TAU * f64::from(i) / f64::from(ring);
                if w.holds(dir(th)) {
                    let x = h.f(r, th);
                    signs.0 |= x > 0.0;
                    signs.1 |= x < 0.0;
                    tested += 1;
                }
            }
            assert!(!(signs.0 && signs.1), "{w:?} at r {r:e}");
        }
    }
    assert!(tested > 0);
    // The hairpin's strands at 2e-3 lie in the wedge from the arm at 219 degrees.
    let hair = [223.7_f64, 243.6].map(|d| dir(d.to_radians()));
    for v in hair {
        assert!(wedges.iter().any(|w| w.holds(v)), "{v:?}");
    }
}

/// The top of the corner ruling, where the offsets touch again (the circle's end).
const TOP: [f64; 3] = [-6.428_88, -3.214_44, 19.416_75];

/// The survey's second refusal beside the node, `0.036` along the corner ruling below the
/// bottom (the pin's `NearTangent` arm there): its middle and size.
const RULING: ([f64; 3], f64) = (
    [
        -20.019_260_178_658_072,
        -9.057_296_550_423_928,
        -0.335_048_905_948_543_3,
    ],
    9.570_235_100_397_895e-6,
);

fn point([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

/// The touch the judge makes at the square of middle `at` and size `size`.
fn touch(at: Point3, size: f64) -> Option<(TouchEnd, Contact)> {
    let [(a, ae), (b, be)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    touch_end([&a, &b], [&ae, &be], at, size, res, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// Both touches are the walls' knot corner pairs, decided from the knots (Newton from the
/// feet lands on a tangency of the extension pieces, `1.7e-5` apart), and both are proved
/// crossings from the quadrants' one-sided forms (row PF2542).
#[test]
fn the_touches_are_the_knot_corners_and_cross() {
    use scx_num::vector2d::Point2;
    for (at, v) in [(NODE, 0.0), (TOP, 1.0)] {
        let (end, contact) = touch(point(at), 1e-5).unwrap_or_else(|| panic!("no touch at {at:?}"));
        assert_eq!(end.uv, [Point2::new(0.0, v), Point2::new(4.0, v)], "{at:?}");
        assert_eq!(contact, Contact::Crossing, "{at:?}");
        assert!((end.point - point(at)).length() < 1e-5, "{:?}", end.point);
    }
}

/// The node covers the survey's refusal `0.036` down the ruling, past the touch's reach cap
/// (`sqrt(res * size) = 0.014`): along the ruling the nets stay within the resolution of each
/// other (their relative form's null direction), proved from the one-sided jets. The same
/// distance across the ruling toward the arc face, where the nets part faster (the arc
/// wall's curvature against the line wall's), is not covered: the bound there is above the
/// resolution, and a refusal there stands.
#[test]
fn the_corner_covers_its_ruling_but_not_across_it() {
    let [(a, _), (b, _)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (end, _) = touch(point(NODE), 1e-5).unwrap_or_else(|| panic!("no touch"));
    let (at, size) = (point(RULING.0), RULING.1);
    assert!(covered([&a, &b], &end, at, size, res));
    let along = at - end.point;
    let n = a
        .normal(end.uv[0], [scx_nurbs::Approach::Above; 2])
        .unwrap_or_else(|| panic!("a normal"));
    let across = n.as_vec().cross(along);
    // Toward the arc face the nets part as the arc's curvature against the line wall's
    // (relative form about 0.1 there): the bound is past the resolution at this distance, no
    // cover. Toward the walls' extensions both are nearly flat across the ruling and stay
    // within the resolution: covered.
    assert!(!covered([&a, &b], &end, end.point - across, size, res));
    assert!(covered([&a, &b], &end, end.point + across, size, res));
}

/// The heights of `s` and the other wall over the plane of normal `n` at `q`: where the line
/// through `q` along `n` meets `s`, from its corner `c` (Newton on the one-sided jets of the
/// quadrant the iterate lies in), as the distance along `n`.
fn height(s: &Surface, c: scx_num::vector2d::Point2, q: Point3, n: scx_num::vector3d::Vec3) -> f64 {
    use scx_num::vector2d::Point2;
    use scx_nurbs::Approach;
    let side = |x: f64, at: f64| {
        if x >= at {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let (mut uv, mut t) = (c, 0.0);
    for _ in 0..40 {
        let j = s.jet::<1>(uv, [side(uv.x, c.x), side(uv.y, c.y)]);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            panic!("a jet at {uv:?}")
        };
        let r = j.point().to_point() - (q + n * t);
        // su du + sv dv - n dt = -r, by Cramer's rule.
        let m = [[su.x, sv.x, -n.x], [su.y, sv.y, -n.y], [su.z, sv.z, -n.z]];
        let det = |m: [[f64; 3]; 3]| {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        let d = det(m);
        let rhs = [-r.x, -r.y, -r.z];
        let col = |k: usize| {
            let mut mm = m;
            for (row, x) in mm.iter_mut().zip(rhs) {
                row[k] = x;
            }
            det(mm) / d
        };
        let (du, dv, dt) = (col(0), col(1), col(2));
        uv = Point2::new(uv.x + du, uv.y + dv);
        t += dt;
        if du.abs() + dv.abs() < 1e-15 {
            break;
        }
    }
    t
}

/// The top touch's arms (row PF2546) are the four directions the walls cross along out of
/// it: on the ring of radius `1e-2` about the corner the walls' height difference changes
/// sign across each arm, read from the walls themselves (`3` degrees either side).
#[test]
fn the_top_touch_has_four_arms_the_walls_cross_along() {
    let [(a, _), (b, _)] = walls();
    let (end, _) = touch(point(TOP), 1e-5).unwrap_or_else(|| panic!("no touch"));
    let got = arms([&a, &b], &end);
    assert_eq!(got.len(), 4, "{got:?}");
    let n = a
        .normal(end.uv[0], [scx_nurbs::Approach::Above; 2])
        .unwrap_or_else(|| panic!("a normal"))
        .as_vec();
    let (r, w) = (1e-2, 3.0_f64.to_radians());
    for arm in &got {
        let d = arm.d;
        let across = n.cross(d);
        let f = |s: f64| {
            let q = end.point + (d * cos(w) + across * (s * sin(w))) * r;
            height(&a, end.uv[0], q, n) - height(&b, end.uv[1], q, n)
        };
        let (lo, hi) = (f(-1.0), f(1.0));
        assert!(lo * hi < 0.0, "arm {d:?}: {lo:e} {hi:e}");
    }
}

/// The march's stall (row PF2546) was a leftover seed `6e-5` from the top touch, inside the
/// square about it where the corner proves the walls within the resolution of each other:
/// that square is the touch's own, and no branch leaves from a seed in it.
#[test]
fn the_top_touch_covers_the_stalled_seed() {
    let [(a, _), (b, _)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (end, _) = touch(point(TOP), 1e-5).unwrap_or_else(|| panic!("no touch"));
    assert!(covered([&a, &b], &end, end.point, 6e-5, res));
}

/// The bottom corner at `t = 2` (row PF2533), where the walls' knot corners meet.
const T2_BOTTOM: [f64; 3] = [-20.0, -8.095_768_754_985_35, -0.611_476_381_808_779_8];

/// Row PF2533: at `t = 2` the walk goes on past both corners across their clear wedges, and
/// the spans beside the bottom corner (a hyperbola's tip about `8e-5` across, `2.5e-3` from
/// the corner, where the Krawczyk test fails) are proved by their brackets. Two arcs end at
/// each corner. The bottom corner's narrow lobe is walked across sampled (its strands lie
/// along a knot ray of the arc wall's net), so the answer owes `KnotRayStrand`.
#[test]
fn the_t2_walls_meet_through_both_corners() {
    let t = pair_of(walls_of(include_str!("pf2533_slot_t2.txt")))
        .unwrap_or_else(|e| panic!("refused: {e:?}"));
    for at in [T2, T2_BOTTOM] {
        let ends: usize = t.branches.iter().map(|b| ends_at(b, point(at), 1e-5)).sum();
        assert_eq!(ends, 2, "{at:?}: {} branches", t.branches.len());
    }
    assert_eq!(t.owed, Some(scx_num::cert::Owed::KnotRayStrand));
}

/// The hairpins the corners' clear wedges force (row PF2533, ruled 12-10), at the reach the
/// march reads them: at `t = 1`'s top corner the wedge nearest the corner (far about
/// `1.1e-4`) has the hairpin's tip within the resolution of net A's crease rays, with the
/// same proved sign on both sides of it (a tip by a ray), so it is open and the branch ends
/// there. At `t = 2`'s top corner the wedge at far `4.6e-4` is proved: the strands proved
/// apart on the arc at `1.8e-3`, no possible zero by a ray. At `t = 2`'s bottom corner the
/// narrow lobe between the arms at `55` and `60` degrees is one unproved run from about
/// `1e-3` out, beside net B's ray: its two arms' strands, sampled.
#[test]
fn each_corner_s_wedges_read_their_hairpins() {
    let res = Resolution::DEFAULT.zone().mm();
    let verdicts = |[(a, ae), (b, be)]: [(Surface, Extent2d); 2], at: [f64; 3]| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (end, _) = touch_end(
            [&a, &b],
            [&ae, &be],
            point(at),
            1e-5,
            res,
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{e:?}"))
        .unwrap_or_else(|| panic!("no touch at {at:?}"));
        let cap = super::super::march::node_reach(res, end.point.max_dimension()).1;
        clear([&a, &b], &end, cap, res)
            .iter()
            .map(|w| (w.far, w.hairpin))
            .collect::<Vec<_>>()
    };
    let t1 = verdicts(walls(), TOP);
    assert!(t1.iter().any(|&(far, _)| far < 2e-4), "{t1:?}");
    for &(far, h) in &t1 {
        if far < 2e-4 {
            assert_eq!(h, Hairpin::Open, "{t1:?}");
        }
    }
    let t2 = || walls_of(include_str!("pf2533_slot_t2.txt"));
    let top = verdicts(t2(), T2);
    assert!(
        top.iter()
            .any(|&(far, h)| h == Hairpin::Proved && (far - 4.6e-4).abs() < 2e-5),
        "{top:?}"
    );
    let bottom = verdicts(t2(), T2_BOTTOM);
    assert!(
        bottom
            .iter()
            .any(|&(far, h)| h == Hairpin::Sampled && (far - 6.1e-5).abs() < 2e-6),
        "{bottom:?}"
    );
}
