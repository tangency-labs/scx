// Written for solidcorex. Apache-2.0.
//! The turn of a round along an arc's top edge and a round up the upright edge at the arc's
//! end (row `PF821`, the fillets corpus's `851-fillet-arc-and-upright`): a torus and a
//! cylinder on one cylindrical wall, whose side rails reach the sharp edge (the top on the
//! front) apart. The round whose rail reaches it further from the corner runs on and is cut by
//! the other's side face, and the other's rail ends on it.
//!
//! The part is a prism `0 <= z <= H` about the wall's axis, the z axis: the front is `y = 0`,
//! the wall `rho = R` from the corner `(R, 0)` to the half-plane `y = x`. The material is
//! outside the wall ([`Wall::Hollow`]) or inside it ([`Wall::Crown`]). With `s = 1` outside and
//! `-1` inside, the top round (radius `a`) is the tube of radius `a` about the circle
//! `rho = R + s a` at `z = H - a`, and the upright one (radius `c`) the cylinder of radius `c`
//! about the vertical through `(sqrt((R + s c)^2 - c^2), c)`. Everything else follows from
//! those two: where the rails end, the mitre's ends, and the volume, the part less the union of
//! what the two rounds take.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;
const H: f64 = 10.0;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    Hollow,
    Crown,
}

impl Wall {
    fn s(self) -> f64 {
        match self {
            Wall::Hollow => 1.0,
            Wall::Crown => -1.0,
        }
    }

    /// The part, its front `y = front` (through the axis at 0).
    fn part(self, front: f64) -> Brep {
        let doc = Document::default();
        let p = Point2::new;
        let start = p((R * R - front * front).sqrt(), front);
        let end = p(R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2);
        let o = p(0.0, 0.0);
        let segs = match self {
            Wall::Hollow => vec![
                Segment::line(start, p(20.0, front)),
                Segment::line(p(20.0, front), p(20.0, 20.0)),
                Segment::line(p(20.0, 20.0), end),
                Segment::arc(o, end, start, Sense::Reversed),
            ],
            Wall::Crown => vec![
                Segment::line(p(3.0, front), start),
                Segment::arc(o, start, end, Sense::Forward),
                Segment::line(end, p(3.0, 3.0)),
                Segment::line(p(3.0, 3.0), p(3.0, front)),
            ],
        };
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The area of the part's profile: the straight sides' shoelace sum and the arc's sector.
    fn area(self, front: f64) -> f64 {
        let x = (R * R - front * front).sqrt();
        let arc = R * R * (FRAC_PI_4 - fmath::asin(front / R));
        match self {
            Wall::Hollow => 0.5 * (400.0 - 40.0 * front + x * front - arc),
            Wall::Crown => 0.5 * (arc + 6.0 * front - x * front - 9.0),
        }
    }
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// Rounds the arc's top edge and the upright at `r` (`swap`: asked the other way
/// round), on the part moved by `map`.
fn blended(
    part: &Brep,
    front: f64,
    r: f64,
    swap: bool,
    map: Option<&Map>,
) -> Result<Brep, InsertError> {
    // the edges' middles: the arc's, between the corner's angle and 45 degrees
    let from = fmath::atan2(front, (R * R - front * front).sqrt());
    let mid = 0.5 * (from + FRAC_PI_4);
    let arc = edge_at(
        part,
        Point3::new(R * fmath::cos(mid), R * fmath::sin(mid), H),
    );
    let up = edge_at(
        part,
        Point3::new((R * R - front * front).sqrt(), front, 0.5 * H),
    );
    let mut asks = [arc, up].map(|e| BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    });
    if swap {
        asks.reverse();
    }
    let body = map.map_or_else(|| part.clone(), |m| rel::moved(part, m).unwrap());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(&body, &asks, &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    Ok(body)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The corner's closed forms.
struct Truth {
    /// The top round's spine: the distance from the wall's axis.
    rho: f64,
    /// Whether the top round is the deeper of the two.
    top_deep: bool,
    /// The upright round's axis, on the plane of the profile.
    axis: [f64; 2],
    /// The shallower round's side rail's end, the deeper one's, and the shared rails'
    /// crossing: the mitre runs from the first to the last, the cut between the first two.
    at: [Point3; 3],
    volume: f64,
}

fn truth(wall: Wall, front: f64, r: f64) -> Truth {
    let s = wall.s();
    let rho = R + s * r;
    let yc = front + r;
    let xc = (rho * rho - yc * yc).sqrt();
    let on_wall = R / rho;
    let shared = Point3::new(xc * on_wall, yc * on_wall, H - r);
    // where the top round's rail reaches the sharp edge; the upright's does at `xc`
    let reach = (rho * rho - front * front).sqrt();
    let top_deep = s * (reach - xc) > 0.0;
    let at = if top_deep {
        // the top round runs on to the front, and the upright's rail `x = xc` there ends on it
        let off = fmath::hypot(xc, front) - rho;
        let z = H - r + (r * r - off * off).sqrt();
        [
            Point3::new(xc, front, z),
            Point3::new(reach, front, H),
            shared,
        ]
    } else {
        // the upright runs on to the top: its cut is the circle of radius `r` about its axis,
        // which is on the top round's rail's own circle, `rho` about the wall's axis; that
        // rail ends where the two meet on the front's side
        let half = fmath::asin(0.5 * r / rho);
        let t = fmath::atan2(yc, xc) - 2.0 * half;
        let p = Point3::new(rho * fmath::cos(t), rho * fmath::sin(t), H);
        [p, Point3::new(xc, front, H), shared]
    };
    // what the two rounds take at a height where the top one's section is `w` from the wall:
    // the strip between the wall and `R + s w`, above the front, and beside it the points
    // between the strip and the upright's circle, over the heights `y = yc - r cos f` that
    // circle spans from the front to the wall
    let strip = |q: f64| {
        0.5 * (q * q * (FRAC_PI_4 - fmath::asin(front / q))
            - front * (q * q - front * front).sqrt())
    };
    let last = fmath::acos((yc - yc * on_wall) / r);
    let n = 1000;
    let mids = |to: f64| {
        let h = to / f64::from(n);
        (0..n).map(move |i| (h * (f64::from(i) + 0.5), h))
    };
    let taken = |w: f64| {
        let far = R + s * w;
        let beside: f64 = mids(last)
            .map(|(f, h)| {
                let y = yc - r * fmath::cos(f);
                let circle = xc - s * r * fmath::sin(f);
                let wall = (far * far - y * y).sqrt();
                (s * (circle - wall)).max(0.0) * r * fmath::sin(f) * h
            })
            .sum();
        s * (strip(far) - strip(R)) + beside
    };
    // the top round's section: `w = r (1 - cos p)` at the height `H - r + r sin p`
    let layers: f64 = mids(FRAC_PI_2)
        .map(|(p, h)| taken(r * (1.0 - fmath::cos(p))) * r * fmath::cos(p) * h)
        .sum();
    Truth {
        rho,
        top_deep,
        axis: [xc, yc],
        at,
        volume: wall.area(front) * H - taken(0.0) * (H - r) - layers,
    }
}

/// The corner of `body` (moved by `map`) is the true one: its three vertices, the cut and the
/// mitre between them, and every point of the mitre on both rounds and between the rails of
/// each, so it meets neither face's rails but at its ends.
fn judge(body: &Brep, wall: Wall, front: f64, r: f64, map: Option<&Map>) {
    let t = truth(wall, front, r);
    let s = wall.s();
    let name = format!(
        "{wall:?} front {front} r {r} {}",
        map.map_or("", |m| m.name)
    );
    let put = |p: Point3| map.map_or(p, |m| m.point(p));
    let [stop, low, shared] = t.at.map(|p| {
        let v = body
            .vertices()
            .find(|v| (v.point() - put(p)).length() < 1e-6);
        assert!(v.is_some(), "{name}: no vertex at {p:?}");
        v.unwrap().id()
    });
    // 5 of the part's 8 vertices, two at each round's far end and the corner's 3: 2 where the
    // rails reach the sharp edge together, with no cut
    let cut = stop != low;
    assert_eq!(body.vertices().count(), 11 + usize::from(cut), "{name}");
    let between = |p, q| {
        body.edges()
            .find(|e| e.ends() == [p, q] || e.ends() == [q, p])
            .unwrap_or_else(|| panic!("{name}: no edge between the corner's vertices"))
    };
    if cut {
        between(stop, low);
    }
    // the upright's front rail runs from the bottom to its own end, and no further
    let foot = put(Point3::new(t.axis[0], front, 0.0));
    let foot = body
        .vertices()
        .find(|v| (v.point() - foot).length() < 1e-6)
        .unwrap()
        .id();
    between(foot, if t.top_deep { stop } else { low });
    let EdgeShape::Curve { curve, interval } = between(stop, shared).shape() else {
        panic!("{name}: the mitre has no curve");
    };
    // the mitre's points in the part's own frame
    let o = put(Point3::new(0.0, 0.0, 0.0));
    let [ex, ey, ez] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        .map(|e| put(Point3::new(e[0], e[1], e[2])) - o);
    let near = 1e-3;
    for i in 0..=400 {
        let q = curve.point(interval.min() + interval.length() * f64::from(i) / 400.0) - o;
        let (x, y, z) = (q.dot(ex), q.dot(ey), q.dot(ez));
        let rho = fmath::hypot(x, y);
        let tube = fmath::hypot(rho - t.rho, z - (H - r));
        let round = fmath::hypot(x - t.axis[0], y - t.axis[1]);
        assert!(
            (tube - r).abs() < 2e-5 && (round - r).abs() < 2e-5,
            "{name}: {i} {tube} {round}"
        );
        // past the upright's front rail, the top round's top rail, and both wall rails
        let [ox, oy] = t.axis;
        let inside = [
            s * (ox - x),
            s * (t.rho - rho),
            z - (H - r),
            (x * oy - y * ox) / fmath::hypot(ox, oy),
        ];
        let p = Point3::new(x, y, z);
        let ends = [t.at[0], t.at[2]].map(|e| (p - e).length());
        let least = if ends[0] > near && ends[1] > near {
            0.0
        } else {
            -2e-5
        };
        for (k, d) in inside.into_iter().enumerate() {
            assert!(
                d >= least,
                "{name}: the mitre is past rail {k} by {d} at {i}, {p:?}"
            );
        }
    }
    let v = mass(body);
    assert!(
        (v - t.volume).abs() < 1e-7 * t.volume,
        "{name}: volume {v}, {}",
        t.volume
    );
}

fn sweep(wall: Wall, front: f64, radii: &[f64]) {
    let part = wall.part(front);
    for &r in radii {
        for swap in [false, true] {
            let body = blended(&part, front, r, swap, None).unwrap();
            judge(&body, wall, front, r, None);
        }
    }
}

/// Outside the wall the top round is the deeper.
#[test]
fn the_top_round_runs_on_to_the_front() {
    sweep(Wall::Hollow, 0.0, &[1.0, 2.0, 3.0]);
}

/// Inside the wall the upright is the deeper.
#[test]
fn inside_the_wall_the_upright_runs_on_to_the_top() {
    sweep(Wall::Crown, 0.0, &[1.0, 2.0, 3.0]);
}

/// A front beside the axis makes the upright the deeper outside the wall too, and its cut by
/// the top is a circle still.
#[test]
fn the_upright_runs_on_where_the_front_is_past_the_axis() {
    sweep(Wall::Hollow, -1.0, &[1.0]);
    sweep(Wall::Hollow, -2.0, &[1.0]);
    sweep(Wall::Crown, 1.0, &[1.0]);
    sweep(Wall::Crown, 2.0, &[1.0]);
}

/// Off the axis by half the radius both side rails reach the sharp edge at one point: neither
/// round is the deeper, they close in one mitre, and there is no cut. A little to the side
/// where the upright is the deeper, the cut is short.
#[test]
fn rails_that_reach_the_sharp_edge_together_close_in_one_mitre() {
    for (wall, way) in [(Wall::Hollow, -1.0), (Wall::Crown, 1.0)] {
        sweep(wall, -0.5, &[1.0]);
        sweep(wall, -0.5 + way * 1e-3, &[1.0]);
    }
}

/// Where the top round is the deeper and the front does not hold its axis, its cut by the
/// front has no closed form: the pin marches the torus and the front
/// (`calc_fillet_int_side_face`), and so does scx (sampled, `Owed::SideFaceTurn`). Before,
/// it was refused. The corner is the true one, in either order.
#[test]
fn a_torus_cut_off_its_axis_is_marched() {
    for (wall, front) in [
        (Wall::Hollow, -0.4),
        (Wall::Hollow, -0.1),
        (Wall::Hollow, 1.0),
        (Wall::Crown, -0.6),
        (Wall::Crown, -1.0),
    ] {
        assert!(truth(wall, front, 1.0).top_deep);
        sweep(wall, front, &[1.0]);
    }
}

/// Nearer the tie than that, what the top round takes of the upright's rail is under the
/// document's zone: the corner is the same one, however thin its cut (row `PF8620`). With the
/// upright run on instead, its cut ran back along the front rail, and the volume and the
/// vertices did not show it.
#[test]
fn a_torus_deeper_by_less_than_the_zone_still_runs_on() {
    for (wall, front) in [
        (Wall::Hollow, -0.47),
        (Wall::Hollow, -0.499),
        // the two ends 2.002e-5 and 2.003e-5 apart: the cut is hardly longer than it may be
        (Wall::Hollow, -0.49978),
        (Wall::Crown, -0.50018),
        (Wall::Crown, -0.53),
        (Wall::Crown, -0.501),
    ] {
        assert!(truth(wall, front, 1.0).top_deep);
        sweep(wall, front, &[1.0]);
        let body = blended(&wall.part(front), front, 1.0, false, None).unwrap();
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{wall:?} front {front}: {full:?}");
    }
}

/// A moved part's rounds are the moved rounds, whichever order they are asked in.
#[test]
fn a_mirrored_and_a_turned_part_round_the_same() {
    for (wall, r) in [(Wall::Hollow, 2.0), (Wall::Crown, 1.0)] {
        let part = wall.part(0.0);
        for m in [rel::mirrored(), rel::turned()] {
            for swap in [false, true] {
                let body = blended(&part, 0.0, r, swap, Some(&m)).unwrap();
                judge(&body, wall, 0.0, r, Some(&m));
            }
        }
    }
}

/// The pin's D prism (`issue_2343_curved_setback.rs`, `d_prism_case`): a disc of radius 10
/// less `x > 4`, 10 high, its top's chord rounded 2 and its top's arc 3. At each end of the
/// chord the chord's round (a cylinder) and the arc's (a torus) turn on the top across the
/// upright sharp edge, their side rails reaching it apart: the torus runs on and is cut by
/// the flat face, off its axis, marched (sampled, `Owed::SideFaceTurn`). Before, it was
/// refused `ViaSetback { Turn(Mitre), NotPlanar }`. The volume is the prism less the union
/// of what the two rounds take: at height `z` the D of the disc of radius `10 - w_t(z)`
/// less `x > 4 - w_c(z)`, `w` each round's section's depth from its face.
#[test]
fn the_d_prism_chord_and_arc_turn_across_the_upright() {
    let doc = Document::default();
    let up = |o: Point3| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mm = Length::from_mm;
    let disc = made::cylinder(&up(Point3::new(0.0, 0.0, 0.0)), mm(10.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let cut = made::block(
        &up(Point3::new(4.0, -50.0, -50.0)),
        [mm(50.0), mm(100.0), mm(100.0)],
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let part = scx_boolean::boolean(&disc, &cut, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let chord = edge_at(&part, Point3::new(4.0, 0.0, 10.0));
    let arc = edge_at(&part, Point3::new(-10.0, 0.0, 10.0));
    let asks = [(chord, 2.0), (arc, 3.0)].map(|(e, r)| BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    });
    let body = blend_with(&part, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert_eq!(body.faces().count(), 6);
    // the disc of radius `r` less `x > a`
    let d = |r: f64, a: f64| {
        core::f64::consts::PI * r * r - (r * r * fmath::acos(a / r) - a * (r * r - a * a).sqrt())
    };
    let slice = |z: f64| {
        let depth = |r: f64, top: f64| {
            let h = z - (top - r);
            if h > 0.0 {
                r - (r * r - h * h).max(0.0).sqrt()
            } else {
                0.0
            }
        };
        d(10.0 - depth(3.0, H), 4.0 - depth(2.0, H))
    };
    // over the top 3 by `z = 10 - s^2`, smooth in `s`, split where the chord's round starts
    let n = 4000;
    let part_of = |a: f64, b: f64| {
        let h = (b - a) / f64::from(n);
        (0..n)
            .map(|i| {
                let s = a + h * (f64::from(i) + 0.5);
                slice(H - s * s) * 2.0 * s * h
            })
            .sum::<f64>()
    };
    let truth =
        7.0 * d(10.0, 4.0) + part_of(0.0, 2.0_f64.sqrt()) + part_of(2.0_f64.sqrt(), 3.0_f64.sqrt());
    let v = mass(&body);
    assert!((v - truth).abs() < 1e-7 * truth, "volume {v}, {truth}");
}
