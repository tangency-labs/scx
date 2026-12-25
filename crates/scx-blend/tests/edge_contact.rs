// Written for solidcorex. Apache-2.0.
//! The pin's edge-contact rounds (#24374/#24737, its `tangent_rollover.rs` tests
//! `concave_round_on_rib_rolls_onto_sharp_top_edges`,
//! `concave_round_edge_contact_variants_and_l_wall_margin` and
//! `l_bracket_past_both_faces_refuses_round`; row PF1865): a concave round wider than the
//! face it rolls off, whose far edge is sharp and convex, rolls on that edge
//! ([`scx_blend`]'s edge roll). Each body is checked against its closed form: in the section
//! square to the edge (or through the axis) the round adds the triangle `P F Q` (the edge
//! `P`, the ball's foot `F` on the kept face, the far edge `Q`) less the ball's segment over
//! the chord `F Q`, times the length (or turned about the axis, Pappus).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, RollWhy, Size, blend};
use scx_brep::FaceId;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The region of `segs` in world (x, z), extruded along y from `y = 10` to `y = -10`.
fn slab_of(segs: Vec<Segment>) -> Brep {
    slab_long(segs, 20.0)
}

/// [`slab_of`], `long` along y from `y = 10` down.
fn slab_long(segs: Vec<Segment>, long: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 10.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(long)), &doc)
        .unwrap()
        .body
}

/// The polygon `profile` in world (x, z), extruded 20 along y.
fn slab(profile: &[[f64; 2]]) -> Brep {
    slab_of(lines(profile))
}

/// The sides of the polygon `profile`.
fn lines(profile: &[[f64; 2]]) -> Vec<Segment> {
    let n = profile.len();
    (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn rounded(body: &Brep, asks: &[(Vec<EdgeId>, f64)]) -> Result<Blended, InsertError> {
    rounded_in(Settings::new().proofs, body, asks)
}

fn rounded_in(
    proofs: Proofs,
    body: &Brep,
    asks: &[(Vec<EdgeId>, f64)],
) -> Result<Blended, InsertError> {
    rounded_with(&Settings::new().with_proofs(proofs), body, asks)
}

fn rounded_with(
    settings: &Settings,
    body: &Brep,
    asks: &[(Vec<EdgeId>, f64)],
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} != {b}");
}

/// The section the ball adds rolling on the far edge `q`, the kept face the line from the
/// edge `p` along the unit `k`, the ball on the side of the unit `m` (square to `k`), radius
/// `r`: its area and its moment about `x = 0`. The centre `c` is `r` off the kept face and
/// `r` from `q` (the root farther along `k`), the foot `f = c - r m`; the region is the
/// triangle `p f q` less the ball's segment over the chord `f q` (a short arc).
fn rolled(p: [f64; 2], k: [f64; 2], m: [f64; 2], q: [f64; 2], r: f64) -> (f64, f64) {
    let b = [p[0] + m[0] * r, p[1] + m[1] * r];
    let d = [b[0] - q[0], b[1] - q[1]];
    let dk = d[0] * k[0] + d[1] * k[1];
    let t = -dk + (dk * dk - (d[0] * d[0] + d[1] * d[1] - r * r)).sqrt();
    let c = [b[0] + k[0] * t, b[1] + k[1] * t];
    let f = [c[0] - m[0] * r, c[1] - m[1] * r];
    let tri = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        let area = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])).abs();
        (area, area * (a[0] + b[0] + c[0]) / 3.0)
    };
    let (t_area, t_moment) = tri(p, f, q);
    let (dx, dy) = (q[0] - f[0], q[1] - f[1]);
    let chord = (dx * dx + dy * dy).sqrt();
    let a = fmath::asin(chord / (2.0 * r));
    let mid = [0.5 * (f[0] + q[0]), 0.5 * (f[1] + q[1])];
    let to = [mid[0] - c[0], mid[1] - c[1]];
    let to_len = (to[0] * to[0] + to[1] * to[1]).sqrt();
    let sector = r * r * a;
    let sector_x = c[0] + to[0] / to_len * 2.0 * r * fmath::sin(a) / (3.0 * a);
    let (c_area, c_moment) = tri(c, f, q);
    let seg_area = sector - c_area;
    let seg_moment = sector * sector_x - c_moment;
    (t_area - seg_area, t_moment - seg_moment)
}

/// The pin's own closed form for a rib of height `h` square to the floor
/// (`edge_contact_section`).
fn edge_contact_section(r: f64, h: f64) -> f64 {
    let c = (r * r - (r - h) * (r - h)).sqrt();
    r * c - (c * (r - h) + r * r * fmath::asin(c / r)) / 2.0
}

/// A rib 2 wide and `h` high on a 20 x 20 x 2 plate, along y.
fn rib(h: f64) -> Brep {
    slab(&[
        [-10.0, -2.0],
        [10.0, -2.0],
        [10.0, 0.0],
        [1.0, 0.0],
        [1.0, h],
        [-1.0, h],
        [-1.0, 0.0],
        [-10.0, 0.0],
    ])
}

/// The round of a rib's foot edge (x = 1, z = 0), its height 1, at each of the pin's radii:
/// the ball is off the side wall and rolls on the top edge (1, 1). The added section is the
/// pin's `edge_contact_section` and the triangle less the segment, which agree.
#[test]
fn a_round_past_a_rib_s_side_rolls_on_its_top_edge() {
    for r in [1.02, 1.25, 2.0, 5.0] {
        let body = rib(1.0);
        let e = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        let (area, _) = rolled([1.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], r);
        close(area, edge_contact_section(r, 1.0), 1e-13);
        close(vol(out) - vol(&body), 20.0 * area, 1e-11);
        assert_eq!(got.made.len(), 1, "r {r}");
        assert!(matches!(
            out.face(got.made[0].face()).unwrap().surface(),
            Surface::Cylinder(_)
        ));
        // the side wall is rolled away; the top edge stays, the round's edge
        assert_eq!(out.faces().count(), 10, "r {r}");
    }
}

/// Both foot edges of the rib rounded at 1.25 (the pin's `!lone`, `Apart::Clear`), asked as
/// one ask and as two: each side rolls on its own top edge, each the one side's section.
/// Main built the round continued past each top edge and trimmed at the top's plane (a flat
/// ledge under a ball that touches no wall), 0.0253 more each way.
#[test]
fn both_sides_of_a_rib_roll_on_their_top_edges() {
    let body = rib(1.0);
    let e0 = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    let e1 = edge_at(&body, Point3::new(-1.0, 0.0, 0.0));
    let want = 40.0 * edge_contact_section(1.25, 1.0);
    for asks in [
        vec![(vec![e0, e1], 1.25)],
        vec![(vec![e0], 1.25), (vec![e1], 1.25)],
    ] {
        let got = rounded(&body, &asks).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), want, 1e-11);
        assert_eq!(got.made.len(), 2);
        assert_eq!(out.faces().count(), 10);
        let mut edges: Vec<EdgeId> = got.made.iter().map(scx_blend::MadeFace::edge).collect();
        edges.sort_unstable();
        let mut asked = vec![e0, e1];
        asked.sort_unstable();
        assert_eq!(edges, asked);
    }
}

/// The pin's leaning rib (an 80 degree wall 0.4121759 high), rounded at 2: the ball rolls
/// on the slanted wall's top edge. The pin's volume (2.8908665963295546, to 1e-6) is 2.5e-9
/// under the closed form, which scx meets.
#[test]
fn a_round_past_a_leaning_rib_rolls_on_its_top_edge() {
    let (h, r) = (0.4121759_f64, 2.0_f64);
    let d = h / fmath::tan(80.0_f64.to_radians());
    let body = slab(&[
        [-10.0, -2.0],
        [10.0, -2.0],
        [10.0, 0.0],
        [1.5, 0.0],
        [1.5 - d, h],
        [-1.5 + d, h],
        [-1.5, 0.0],
        [-10.0, 0.0],
    ]);
    let e = edge_at(&body, Point3::new(1.5, 0.0, 0.0));
    let got = rounded(&body, &[(vec![e], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let (area, _) = rolled([1.5, 0.0], [1.0, 0.0], [0.0, 1.0], [1.5 - d, h], r);
    close(vol(out) - vol(&body), 20.0 * area, 1e-11);
    assert!((20.0 * area - 2.8908665963295546).abs() < 1e-6);
}

/// The pin's rib under an arc top (sag 0.2 over its 2 width), its foot edges rounded at
/// 1.25, one and both: the top's edges are sharp (the arc meets each wall at a corner), so
/// each ball rolls on its edge as on the flat rib.
#[test]
fn a_round_past_a_rib_under_an_arc_top_rolls_on_its_edge() {
    let (h, sag, r) = (1.0_f64, 0.2_f64, 1.25_f64);
    let rc = (1.0 + sag * sag) / (2.0 * sag);
    let zc = h + sag - rc;
    let pt = |x: f64, z: f64| Point2::new(x, z);
    let body = slab_of(vec![
        Segment::line(pt(-10.0, -2.0), pt(10.0, -2.0)),
        Segment::line(pt(10.0, -2.0), pt(10.0, 0.0)),
        Segment::line(pt(10.0, 0.0), pt(1.0, 0.0)),
        Segment::line(pt(1.0, 0.0), pt(1.0, h)),
        Segment::arc(pt(0.0, zc), pt(1.0, h), pt(-1.0, h), Sense::Forward),
        Segment::line(pt(-1.0, h), pt(-1.0, 0.0)),
        Segment::line(pt(-1.0, 0.0), pt(-10.0, 0.0)),
        Segment::line(pt(-10.0, 0.0), pt(-10.0, -2.0)),
    ]);
    let e0 = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    let e1 = edge_at(&body, Point3::new(-1.0, 0.0, 0.0));
    let one = 20.0 * edge_contact_section(r, h);
    for (edges, n) in [(vec![e0], 1.0), (vec![e0, e1], 2.0)] {
        let got = rounded(&body, &[(edges, r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), n * one, 1e-11);
    }
}

/// The pin's L wall (a 2 thick wall 10 high on a 20 wide, 2 thick floor), its inside edge
/// rounded just past the wall's 8 of height: the ball rolls on the wall's top edge. The pin
/// refuses 8.0001 (its ball 0.14 degrees off the wall's normal, inside the 0.5 degree angle
/// tolerance it takes as the fan's margin) and builds 8.1; both are the closed form here
/// (docs/12 `edge-roll-near-wall-normal-refused`).
#[test]
fn a_round_just_past_an_l_wall_rolls_on_its_top_edge() {
    let body = slab(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 2.0],
        [2.0, 2.0],
        [2.0, 10.0],
        [0.0, 10.0],
    ]);
    let e = edge_at(&body, Point3::new(2.0, 0.0, 2.0));
    for r in [8.0001, 8.1] {
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        let (area, _) = rolled([2.0, 2.0], [1.0, 0.0], [0.0, 1.0], [2.0, 10.0], r);
        close(area, edge_contact_section(r, 8.0), 1e-9);
        close(vol(out) - vol(&body), 20.0 * area, 1e-11);
    }
}

/// The pin's L bracket (both inside faces 35 long) rounded at 36: past both faces, the ball
/// on the wall's top edge has its foot off the floor, so no ball of that size touches the
/// floor and the edge. No edge rolls over a smooth edge, so the refusal names the faces' fit
/// (the pin's `RailLeavesFace`, naming 34.99; PF3037): 35, the inside faces used up exactly
/// (row PF6138: no margin off a bound that builds), and a round of it builds.
#[test]
fn an_l_bracket_past_both_faces_is_refused() {
    let body = slab(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 5.0],
        [5.0, 5.0],
        [5.0, 40.0],
        [0.0, 40.0],
    ]);
    let e = edge_at(&body, Point3::new(5.0, 0.0, 5.0));
    let err = rounded(&body, &[(vec![e], 36.0)]).unwrap_err();
    let InsertError::TooLarge { fits, .. } = err else {
        panic!("{err:?}");
    };
    assert!((fits - 35.0).abs() < 1e-9, "{fits}");
    let at = rounded(&body, &[(vec![e], fits)]).unwrap();
    crate::sc::sound("at the fit", &at.done.body);
}

/// The pin's shallow boss (radius 4, 0.3 high on a plate), its foot rounded at 0.6: the
/// ball is off the boss's cylinder wall and rolls on its sharp top rim; the round is the
/// torus the ball sweeps, the section turned about the axis (Pappus). The pin refuses it
/// (`RailLeavesFace`, naming 0.29: its trace is not taken onto a curved edge's rim); main
/// built the round continued past the rim and trimmed at the boss's top, a ledge under a
/// ball touching no wall (docs/12 `boss-rim-edge-roll-refused`).
#[test]
fn a_round_past_a_shallow_boss_rolls_on_its_rim() {
    let (body, e) = shallow_boss();
    let got = rounded(&body, &[(vec![e], 0.6)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out) - vol(&body), shallow_boss_added(), 1e-11);
    assert_eq!(got.made.len(), 1);
    assert!(matches!(
        out.face(got.made[0].face()).unwrap().surface(),
        Surface::Torus(_)
    ));
}

/// What the ball of radius 0.6 adds round [`shallow_boss`]'s foot (Pappus).
fn shallow_boss_added() -> f64 {
    let (_, moment) = rolled([4.0, 0.0], [1.0, 0.0], [0.0, 1.0], [4.0, 0.3], 0.6);
    2.0 * PI * moment
}

/// A boss of radius 4 and height 0.3 on a 20 x 20 x 2 plate, and its foot circle.
fn shallow_boss() -> (Brep, EdgeId) {
    let doc = Document::default();
    let plate = slab(&[[-10.0, 0.0], [10.0, 0.0], [10.0, 2.0], [-10.0, 2.0]]);
    let up = Frame::new(
        Point3::new(0.0, 0.0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&up, mm(4.0), mm(0.3), &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&plate, &boss, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                (c.frame().origin().z - 2.0).abs() < 1e-12 && (c.radius().mm() - 4.0).abs() < 1e-12
            }
            _ => false,
        })
        .unwrap()
        .id();
    (body, e)
}

/// The ring `13 <= rho <= 14` (z from -2 to 0) with a tab on its top: the ring's sector
/// within `0.4` rad of the x axis, height 1. The concave edge at the foot of the tab's end
/// face at `+0.4` (a radial line) rounded r (> 1): the ball rolls on the tab's top edge, and the
/// strip ends on the ring's two cylinders, not on planes square to the edge.
fn ring_tab() -> (Brep, EdgeId) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let mut op = |a: &Brep, b: &Brep, o: scx_boolean::BooleanOp| {
        scx_boolean::boolean(a, b, o, &mut cx).unwrap().body
    };
    let cyl = |z: f64, rho: f64, h: f64| made::cylinder(&at(z), mm(rho), mm(h), &doc).unwrap().body;
    let ring = op(
        &cyl(-2.0, 14.0, 2.0),
        &cyl(-2.0, 13.0, 2.0),
        scx_boolean::BooleanOp::Subtract,
    );
    let (c4, s4) = (fmath::cos(0.4), fmath::sin(0.4));
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (
        Point2::new(15.0 * c4, -15.0 * s4),
        Point2::new(15.0 * c4, 15.0 * s4),
    );
    let region = Region::new(
        vec![
            Segment::line(o, a),
            Segment::arc(o, a, b, Sense::Forward),
            Segment::line(b, o),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let wedge = made::extrude(&region, &at(0.0), Span::new(mm(0.0), mm(1.0)), &doc)
        .unwrap()
        .body;
    let top = op(
        &cyl(0.0, 14.0, 1.0),
        &cyl(0.0, 13.0, 1.0),
        scx_boolean::BooleanOp::Subtract,
    );
    let tab = op(&wedge, &top, scx_boolean::BooleanOp::Intersect);
    let body = op(&ring, &tab, scx_boolean::BooleanOp::Union);
    let e = edge_at(&body, Point3::new(13.5 * c4, 13.5 * s4, 0.0));
    (body, e)
}

/// What the ball of radius `r` adds rolling from the ring's top onto the tab's top edge
/// ([`ring_tab`]): in the section square to the edge (`t` off the end face, `z` up) the
/// region under the arc from the foot `(tc, 0)` to the top edge `(0, 1)`, centre `(tc, r)`;
/// each line along the edge at `t` crosses the ring for `sqrt(14^2 - t^2) - sqrt(13^2 - t^2)`.
/// Integrated in closed form along the edge, then over the arc's angle by Simpson's rule (a
/// smooth integrand; 20000 steps, converged to the last digit shown below).
fn ring_tab_added(r: f64) -> f64 {
    let tc = (r * r - (r - 1.0) * (r - 1.0)).sqrt();
    let end = fmath::acos((r - 1.0) / r);
    let g = |a: f64, rr: f64| 0.5 * (a * (rr * rr - a * a).sqrt() + rr * rr * fmath::asin(a / rr));
    let f = |p: f64| {
        let a = tc - r * fmath::sin(p);
        (g(a, 14.0) - g(a, 13.0)) * r * fmath::sin(p)
    };
    let n = 20_000;
    let h = end / f64::from(n);
    let mut s = f(0.0) + f(end);
    for i in 1..n {
        s += if i % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(i));
    }
    s * h / 3.0
}

/// The pin's "curved cylindrical ends" variant of
/// `concave_round_edge_contact_variants_and_l_wall_margin` (r 1.02): its round ends on the
/// ring's cylinders (the pin's `end_rail_on_rolled_edge_end`). The pin adds 0.223128632436
/// (probe at 303f928276; its test holds it within 1e-3 of the section times the length, 1);
/// the truth is 0.2231286324463 ([`ring_tab_added`]).
#[test]
fn a_round_past_a_ring_tab_rolls_on_its_edge_and_ends_on_the_ring_s_cylinders() {
    let want = ring_tab_added(1.02);
    close(want, 0.223_128_632_446_338, 1e-13);
    let (body, e) = ring_tab();
    let got = rounded(&body, &[(vec![e], 1.02)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out) - vol(&body), want, 1e-9);
    assert_eq!(got.made.len(), 1);
    assert!(matches!(
        out.face(got.made[0].face()).unwrap().surface(),
        Surface::Cylinder(_)
    ));
}

/// The rib of [`rib`] with both ends cut slanting, the plate and the rib ending on the planes
/// `y = -10 + x / 2` and `y = 10 + x / 2` (the rib built as one extrusion of its section in
/// x, y, the plate and rib as one solid): the strip's ends are oblique planes. Both ends are
/// parallel, so each line along the edge crosses the strip for the edge's length, 20, and the
/// round adds the section times 20 (the pin's `end_rail_on_rolled_edge_end` ends the rail on
/// an oblique end face as on a square one).
#[test]
fn a_round_past_a_rib_with_slanted_ends_ends_on_them() {
    let (body, e) = slanted_rib();
    for r in [1.25, 2.0] {
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(
            vol(out) - vol(&body),
            20.0 * edge_contact_section(r, 1.0),
            1e-11,
        );
        assert_eq!(got.made.len(), 1);
    }
}

/// A rib 2 wide and 1 high on a 20 x 20 x 2 plate, both ended by planes leaning along the
/// rib's width (0.5 along per 1 across), and its foot edge at x = 1.
fn slanted_rib() -> (Brep, EdgeId) {
    let doc = Document::default();
    let k = 0.5;
    let prism = |pts: &[[f64; 2]], z0: f64, h: f64| {
        let n = pts.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % n]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        made::extrude(&region, &frame, Span::new(mm(0.0), mm(h)), &doc)
            .unwrap()
            .body
    };
    let ends = |x: f64| [-10.0 + k * x, 10.0 + k * x];
    let plate = prism(
        &[
            [-10.0, ends(-10.0)[0]],
            [10.0, ends(10.0)[0]],
            [10.0, ends(10.0)[1]],
            [-10.0, ends(-10.0)[1]],
        ],
        -2.0,
        2.0,
    );
    let rib = prism(
        &[
            [-1.0, ends(-1.0)[0]],
            [1.0, ends(1.0)[0]],
            [1.0, ends(1.0)[1]],
            [-1.0, ends(-1.0)[1]],
        ],
        0.0,
        1.0,
    );
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&plate, &rib, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(1.0, k, 0.0));
    (body, e)
}

/// `int_0^x sqrt(R^2 - u^2) du`.
fn under_circle(x: f64, rr: f64) -> f64 {
    0.5 * (x * (rr * rr - x * x).sqrt() + rr * rr * fmath::asin(x / rr))
}

/// What the ball of radius `r` adds rolling from a floor onto the top edge, height 1, of a
/// wall square to it ([`ring_tab_added`]'s section), where a line along the edge at `t` off
/// the wall and height `z` crosses the body for a length whose integral over `t` from 0 to
/// `a` is `across(a, z)`: integrated over the arc's angle by Simpson's rule (a smooth
/// integrand; 20000 steps).
fn rolled_section_across(r: f64, across: impl Fn(f64, f64) -> f64) -> f64 {
    let tc = (r * r - (r - 1.0) * (r - 1.0)).sqrt();
    let end = fmath::acos((r - 1.0) / r);
    let f = |p: f64| {
        let z = r * (1.0 - fmath::cos(p));
        across(tc - r * fmath::sin(p), z) * r * fmath::sin(p)
    };
    let n = 20_000;
    let h = end / f64::from(n);
    let mut s = f(0.0) + f(end);
    for i in 1..n {
        s += if i % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(i));
    }
    s * h / 3.0
}

/// The ring between the walls `rho = outer(z)` and `rho = inner(z)` (each a cone or a
/// cylinder about z, `outer(z) = o - k z`, `inner(z) = i + k z`), z from -2 to 0, and the
/// tab `tab` (a solid cutting the ring's continuation from z 0 to 1) on its top.
fn ring_with_tab(o: f64, i: f64, k: f64, tab: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let mut op = |a: &Brep, b: &Brep, x: scx_boolean::BooleanOp| {
        scx_boolean::boolean(a, b, x, &mut cx).unwrap().body
    };
    let cone = |z0: f64, r0: f64, r1: f64, h: f64| {
        made::cone(&at(z0), [mm(r0), mm(r1)], mm(h), &doc)
            .unwrap()
            .body
    };
    let sub = scx_boolean::BooleanOp::Subtract;
    let ring = op(
        &cone(-2.0, o + 2.0 * k, o, 2.0),
        &cone(-2.0, i - 2.0 * k, i, 2.0),
        sub,
    );
    let top = op(&cone(0.0, o, o - k, 1.0), &cone(0.0, i, i + k, 1.0), sub);
    let tab = op(tab, &top, scx_boolean::BooleanOp::Intersect);
    op(&ring, &tab, scx_boolean::BooleanOp::Union)
}

/// The ring tab of [`ring_tab`] with drafted walls: the ring's outer wall the cone
/// `rho = 14 - z / 5`, its inner `rho = 13 + z / 5` (the tab's walls the same cones). The
/// strip ends on two cones whose axis is square to the edge and meets its line; the tab's end
/// face holds the axis, so its side edges are the cones' rulings. Each line along the edge at
/// `t` off the end face and height `z` crosses the ring for `sqrt(o(z)^2 - t^2) -
/// sqrt(i(z)^2 - t^2)`: the round adds [`rolled_section_across`] of that (the pin's
/// `end_rail_on_rolled_edge_end` ends the rail on the end face whatever its surface).
#[test]
fn a_round_past_a_drafted_ring_tab_ends_on_the_ring_s_cones() {
    let k = 0.2;
    let (c4, s4) = (fmath::cos(0.4), fmath::sin(0.4));
    let doc = Document::default();
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (
        Point2::new(15.0 * c4, -15.0 * s4),
        Point2::new(15.0 * c4, 15.0 * s4),
    );
    let region = Region::new(
        vec![
            Segment::line(o, a),
            Segment::arc(o, a, b, Sense::Forward),
            Segment::line(b, o),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wedge = made::extrude(&region, &frame, Span::new(mm(0.0), mm(1.0)), &doc)
        .unwrap()
        .body;
    let body = ring_with_tab(14.0, 13.0, k, &wedge);
    let e = edge_at(&body, Point3::new(13.5 * c4, 13.5 * s4, 0.0));
    for r in [1.02, 1.25, 2.0] {
        let want = rolled_section_across(r, |a, z| {
            under_circle(a, 14.0 - k * z) - under_circle(a, 13.0 + k * z)
        });
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), want, 1e-9);
        assert_eq!(got.made.len(), 1);
        assert!(matches!(
            out.face(got.made[0].face()).unwrap().surface(),
            Surface::Cylinder(_)
        ));
    }
}

/// A tab on the ring `13 <= rho <= 14` (z from -2 to 0) cut by the plane `y = 3`, off the
/// axis: the tab is the ring's continuation to z 1 with `0 <= x`, `y <= 3`, and its end face
/// at `y = 3` does not hold the axis, so the strip of its foot edge ends on two cylinders
/// whose axis is square to the edge but misses its line. A line along the edge at `t` off the
/// end face crosses the ring for `sqrt(14^2 - (3 + t)^2) - sqrt(13^2 - (3 + t)^2)`. From r 2
/// (row `PF1949`) the plain ball's foot on the ring top at the edge's middle is past the outer
/// wall as well as its foot on the end face above the tab's top, so the face rolled off is
/// read from both sides; the pin builds every radius here (2: 0.5207739171, 2.5:
/// 0.6236011725, 3: 0.7127498158, 4: 0.8654841824, each the integral below).
#[test]
fn a_round_past_an_off_axis_ring_tab_ends_on_the_ring_s_cylinders() {
    let d = 3.0;
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, -5.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = made::block(&frame, [mm(15.0), mm(5.0 + d), mm(1.0)], &doc)
        .unwrap()
        .body;
    let body = ring_with_tab(14.0, 13.0, 0.0, &block);
    let x = 0.5 * ((169.0 - d * d).sqrt() + (196.0 - d * d).sqrt());
    let e = edge_at(&body, Point3::new(x, d, 0.0));
    for r in [1.25, 1.5, 2.0, 2.5, 3.0, 4.0] {
        let want = rolled_section_across(r, |a, _| {
            under_circle(d + a, 14.0)
                - under_circle(d, 14.0)
                - (under_circle(d + a, 13.0) - under_circle(d, 13.0))
        });
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), want, 1e-9);
        assert_eq!(got.made.len(), 1);
    }
}

/// A rib on a drum (row `PF1953`): the drum the cylinder of radius 10 about z (z from 0 to
/// 20), the rib the block `9 <= x <= 11`, `-1 <= y <= 1`; the round of the concave edge where
/// the rib's side `y = 1` meets the drum (the line `x = sqrt 99`, `y = 1`). Past r 1.22 the
/// ball cannot touch the side (1.05 high) and rolls on its top edge `Q = (11, 1)`, keeping the
/// drum: the edge roll with a kept cylinder along the edge. In the section the centre `C` is
/// on the circle of radius `10 + r` and at `r` from `Q`, the foot `F` on the drum where `C`
/// is seen from the axis; the round adds the triangle `P F Q` less the drum's segment over
/// `P F` and the ball's over `F Q`, times 20. The pin builds r 1.5, 2 and 3 at 5.8679025358,
/// 8.0121664767 and 10.9790436772 (each that closed form within 3e-12).
#[test]
fn a_round_past_a_rib_on_a_drum_rolls_on_its_top_edge_keeping_the_drum() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let z = |x: f64, y: f64| {
        Frame::new(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let drum = made::cylinder(&z(0.0, 0.0), mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let rib = made::block(&z(9.0, -1.0), [mm(2.0), mm(2.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let body = scx_boolean::boolean(&drum, &rib, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let p = Point2::new(99.0_f64.sqrt(), 1.0);
    let e = edge_at(&body, Point3::new(p.x, p.y, 10.0));
    let q = Point2::new(11.0_f64, 1.0);
    let segment = |rr: f64, chord: f64| {
        rr * rr * fmath::asin(chord / (2.0 * rr))
            - 0.5 * chord * (rr * rr - 0.25 * chord * chord).sqrt()
    };
    let dist = |a: Point2, b: Point2| fmath::hypot(a.x - b.x, a.y - b.y);
    for r in [1.5_f64, 2.0, 3.0] {
        // C: the circles about the axis (radius 10 + r) and about Q (radius r), the root with y > 1
        let d = fmath::hypot(q.x, q.y);
        let along = ((10.0 + r) * (10.0 + r) - r * r + d * d) / (2.0 * d);
        let h = ((10.0 + r) * (10.0 + r) - along * along).sqrt();
        let c = Point2::new((q.x * along - q.y * h) / d, (q.y * along + q.x * h) / d);
        assert!(c.y > 1.0);
        let f = Point2::new(c.x * 10.0 / (10.0 + r), c.y * 10.0 / (10.0 + r));
        let tri = 0.5 * ((f.x - p.x) * (q.y - p.y) - (q.x - p.x) * (f.y - p.y)).abs();
        let want = 20.0 * (tri - segment(10.0, dist(p, f)) - segment(r, dist(f, q)));
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), want, 1e-9);
        assert_eq!(got.made.len(), 1);
        assert!(matches!(
            out.face(got.made[0].face()).unwrap().surface(),
            Surface::Cylinder(_)
        ));
    }
}

/// The rib of [`rib`] (2 wide, 1 high on a plate 2 thick) with plate and rib cut to the ball
/// of radius 10 about the origin: the strip of the rib's foot edge ends at both ends on the
/// sphere, its side edges arcs. A line along the edge at `x = 1 + t`, height `z`, crosses the
/// ball for `2 sqrt(10^2 - z^2 - x^2)`.
#[test]
fn a_round_past_a_rib_cut_to_a_ball_ends_on_the_sphere() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let plate = made::block(&at(-12.0, -12.0, -2.0), [mm(24.0), mm(24.0), mm(2.0)], &doc)
        .unwrap()
        .body;
    let rib = made::block(&at(-1.0, -12.0, 0.0), [mm(2.0), mm(24.0), mm(1.0)], &doc)
        .unwrap()
        .body;
    let ball = made::sphere(&at(0.0, 0.0, 0.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let mut op = |a: &Brep, b: &Brep, x: scx_boolean::BooleanOp| {
        scx_boolean::boolean(a, b, x, &mut cx).unwrap().body
    };
    let solid = op(&plate, &rib, scx_boolean::BooleanOp::Union);
    let body = op(&solid, &ball, scx_boolean::BooleanOp::Intersect);
    let e = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    for r in [1.25, 2.0] {
        let want = rolled_section_across(r, |a, z| {
            let rho = (100.0 - z * z).sqrt();
            2.0 * (under_circle(1.0 + a, rho) - under_circle(1.0, rho))
        });
        let got = rounded(&body, &[(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out) - vol(&body), want, 1e-9);
        assert_eq!(got.made.len(), 1);
        // The round's rim and the ball's leave one point along each other, and the search for
        // their other meetings is not proved whole there: owed, and said.
        let owed = Owed::SphereEdgeMeetings;
        assert!(out.noted().contains(&Basis::Sampled { owed }), "{r}");
        let mut warned = got.done.report.warnings.iter().map(|w| w.kind);
        assert!(warned.any(|k| k == WarningKind::Sampled { owed }), "{r}");
    }
}

/// The fill an edge-contact round of a rib `h` high at `r` puts over the disc of radius `rho`
/// centred `x0` from the rib's wall on the floor: the section's height
/// `z(x) = r - sqrt(r^2 - (c - x)^2)` (`x` from the wall, `x < c`, none past `c`) integrated
/// over the disc. Across `x` the integral is closed, `F(x) = r x + (u sqrt(r^2 - u^2) + r^2
/// asin(u / r)) / 2` with `u = c - x`, taken from the chord's near end to its far end or `c`;
/// along `y = y0 + rho sin(t)` the chord is `rho cos(t)`, and the integrand is smooth in `t`
/// on each span where the far end stays on one side of `c` (split at `rho cos(t) = c - x0`),
/// so Simpson's rule on each span is exact to rounding.
fn fill_over_floor_disc(r: f64, h: f64, (x0, rho): (f64, f64)) -> f64 {
    let c = (r * r - (r - h) * (r - h)).sqrt();
    assert!(
        x0 - rho > 0.0 && x0 < c,
        "the disc's near half lies under the round"
    );
    let big_f = |x: f64| {
        let u = c - x;
        r * x + (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)) / 2.0
    };
    let g = |t: f64| {
        let half = rho * fmath::cos(t);
        (big_f((x0 + half).min(c)) - big_f(x0 - half)) * rho * fmath::cos(t)
    };
    let simpson = |a: f64, b: f64| {
        let n = 2000;
        let step = (b - a) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| f64::from(if i % 2 == 1 { 4 } else { 2 }) * g(a + step * f64::from(i)))
            .sum();
        (g(a) + g(b) + inner) * step / 3.0
    };
    if x0 + rho <= c {
        return simpson(-PI / 2.0, PI / 2.0);
    }
    // the far end crosses `c` at `|t| = t1`: clipped inside, free outside
    let t1 = fmath::acos((c - x0) / rho);
    simpson(-PI / 2.0, -t1) + simpson(-t1, t1) + simpson(t1, PI / 2.0)
}

/// The rib's plate with a hole r 0.8 through the floor at (2, 8), 1 from the rib's wall, and
/// the rib's foot edge.
fn rib_with_floor_hole(h: f64) -> (Brep, EdgeId) {
    let plate = rib(h);
    let doc = Document::default();
    let axis = Frame::new(
        Point3::new(2.0, 8.0, -3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = made::cylinder(&axis, mm(0.8), mm(5.0), &doc).unwrap().body;
    let body = scx_boolean::boolean(
        &plate,
        &hole,
        scx_boolean::BooleanOp::Subtract,
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let e = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    (body, e)
}

/// SolidCraft's `edge_contact_round_is_cut_by_a_hole_in_the_floor` (row `PF2614`): a hole
/// r 0.8 through the floor at (2, 8), 1 from the rib's wall, under the edge-contact round
/// r 3 (its reach `c = sqrt 5` from the wall covers the whole hole). The hole runs on through
/// the round's fill: the added volume is the uncut round's less its fill over the hole,
/// 13.138234524007567 (main bridged the hole: the uncut 13.746538748877875). SolidCraft's
/// own figure, 13.138233867, is its midpoint sum of the same integral.
#[test]
fn an_edge_contact_round_over_a_hole_through_the_floor_runs_through_its_fill() {
    let (r, h) = (3.0, 1.0);
    let (body, e) = rib_with_floor_hole(h);
    let got = rounded(&body, &[(vec![e], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let want = 20.0 * edge_contact_section(r, h) - fill_over_floor_disc(r, h, (1.0, 0.8));
    close(want, 13.138_234_524_007_567, 1e-14);
    close(vol(out) - vol(&body), want, 1e-11);
}

/// The same test's first pass, R 1.25 (row `PF2660`): the round's reach `c = sqrt 1.5` from
/// the wall ends inside the hole (x 0.2 to 1.8 from the wall), so the hole crosses the
/// round's contact line on the floor. The added volume is the uncut round's less its fill
/// over the part of the hole's disc short of `c`.
#[test]
fn an_edge_contact_round_over_a_hole_across_its_contact_line_runs_through_its_fill() {
    let (r, h) = (1.25, 1.0);
    let (body, e) = rib_with_floor_hole(h);
    let got = rounded(&body, &[(vec![e], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let want = 20.0 * edge_contact_section(r, h) - fill_over_floor_disc(r, h, (1.0, 0.8));
    close(vol(out) - vol(&body), want, 1e-11);
}

/// The same two passes under SolidCraft's options (row `PF2642`, its capture of
/// `edge_contact_round_is_cut_by_a_hole_in_the_floor`): `blend_with` with the turn
/// [`TurnChoice::MitreFirst`](scx_blend::TurnChoice::MitreFirst) and the exact fit, as SolidCraft
/// calls it. The R 1.25 pass once refused `Unrolled` `OffFace` there; both build the closed
/// forms above, Full-clean, by the mitre's own pass (no edge of the round turns), so neither
/// owes the pin's retry.
#[test]
fn edge_contact_rounds_over_a_floor_hole_build_under_mitre_first() {
    let h = 1.0;
    let (body, e) = rib_with_floor_hole(h);
    let opts = scx_blend::BlendOptions {
        turn: scx_blend::TurnChoice::MitreFirst,
        fit: scx_surface::blend::NetFit::Exact,
        ..scx_blend::BlendOptions::default()
    };
    for r in [1.25, 3.0] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let got = scx_blend::blend_with(&body, &asks, &opts, &mut cx)
            .unwrap_or_else(|x| panic!("R {r}: {x:?}"));
        let out = &got.done.body;
        sound(out);
        let full = scx_check::check(out, &mut cx, Scope::Full).unwrap();
        assert_eq!(full.class, Class::Solid, "R {r}: {full:?}");
        assert!(full.is_clean(), "R {r}: {full:?}");
        let want = 20.0 * edge_contact_section(r, h) - fill_over_floor_disc(r, h, (1.0, 0.8));
        close(vol(out) - vol(&body), want, 1e-11);
        assert!(
            got.done.report.warnings.is_empty(),
            "R {r}: {:?}",
            got.done.report.warnings
        );
    }
}

/// Bodies mixing planes, cylinders and NURBS surfaces (row PF5502): `body` with each one of its
/// faces on its exact NURBS image, with all but each one, and with all. `e` rounded at `r` on
/// each, in both proof modes, adds `want`, as on `body` itself: the ball touches the far edge
/// whatever the faces are written as. Rolled past the edge it would add more.
fn every_mix_adds(body: &Brep, e: EdgeId, r: f64, want: f64) {
    let mut wrong = Vec::new();
    for (name, nets) in mixes(body) {
        let mixed = scx_bodyq::nurbs_twin_of(body, &nets).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match rounded_in(proofs, &mixed, &[(vec![e], r)]) {
                Ok(got) => {
                    let out = &got.done.body;
                    sound(out);
                    let added = vol(out) - vol(&mixed);
                    if (added - want).abs() > 1e-9 * want.max(1.0) || got.made.len() != 1 {
                        wrong.push(format!(
                            "{name} {proofs:?}: added {added}, {} made, {:?}",
                            got.made.len(),
                            got.done.report.warnings
                        ));
                    }
                }
                Err(e) => wrong.push(format!("{name} {proofs:?}: {e:?}")),
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "r {r}, want {want}:\n{}",
        wrong.join("\n")
    );
}

/// The faces of `body` to write as nets, by name: all of them, each one, and all but each one.
fn mixes(body: &Brep) -> Vec<(String, Vec<FaceId>)> {
    let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let mut mixes: Vec<(String, Vec<_>)> = vec![("all".into(), ids.clone())];
    for (i, &f) in ids.iter().enumerate() {
        mixes.push((format!("only {i}"), vec![f]));
        let rest = ids.iter().copied().filter(|&x| x != f).collect();
        mixes.push((format!("all but {i}"), rest));
    }
    mixes
}

/// The rib of [`rib`] on mixed faces. Any one face written as a net, even one far from the
/// edge, sent the round to the crease trim, which rolled it on past the top edge and added
/// `20 (r - c)` more (r 5: 40; `c` the foot's distance from the wall).
#[test]
fn a_round_past_a_rib_s_side_reads_its_faces_as_they_are_written() {
    let body = rib(1.0);
    let e = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    for r in [1.25, 2.0, 5.0] {
        every_mix_adds(&body, e, r, 20.0 * edge_contact_section(r, 1.0));
    }
}

/// Ends that cut the strip askew, on mixed faces.
#[test]
fn a_round_past_a_rib_with_slanted_ends_reads_its_faces_as_they_are_written() {
    let (body, e) = slanted_rib();
    every_mix_adds(&body, e, 2.0, 20.0 * edge_contact_section(2.0, 1.0));
}

/// A circle edge: the wall rolled off is a cylinder, or its rational net.
#[test]
fn a_round_past_a_shallow_boss_reads_its_faces_as_they_are_written() {
    let (body, e) = shallow_boss();
    every_mix_adds(&body, e, 0.6, shallow_boss_added());
}

/// The L wall just past its height, on mixed faces.
#[test]
fn a_round_just_past_an_l_wall_reads_its_faces_as_they_are_written() {
    let (body, e) = l_bracket(2.0, 20.0, 10.0);
    every_mix_adds(&body, e, 8.1, 20.0 * edge_contact_section(8.1, 8.0));
}

/// An L bracket `thick` thick, `floor` wide and `wall` high, 20 long, and its inside edge.
fn l_bracket(thick: f64, floor: f64, wall: f64) -> (Brep, EdgeId) {
    l_bracket_long(thick, floor, wall, 20.0)
}

/// [`l_bracket`], `long` along y.
fn l_bracket_long(thick: f64, floor: f64, wall: f64, long: f64) -> (Brep, EdgeId) {
    let profile = [
        [0.0, 0.0],
        [floor, 0.0],
        [floor, thick],
        [thick, thick],
        [thick, wall],
        [0.0, wall],
    ];
    let body = slab_long(lines(&profile), long);
    let e = edge_at(&body, Point3::new(thick, 10.0 - 0.5 * long, thick));
    (body, e)
}

/// A strip 6 long and 4 wide, the ball of 8.5 on a wall 1 high, one square end a net and
/// promotion disabled, so that end cuts the strip. On a floor 10 wide the round is built; on one
/// 3 wide the ball's foot is off it, and the round is refused with the size it is refused with
/// on planes, whatever room the sweep takes past the net.
#[test]
fn a_short_round_cut_by_a_square_net_end_is_refused_off_a_floor_too_narrow_for_its_foot() {
    let (r, long) = (8.5, 6.0);
    for (floor, on) in [(5.0, false), (12.0, true)] {
        let (body, e) = l_bracket_long(2.0, floor, 3.0, long);
        let ends: Vec<FaceId> = body
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => Vec3::from(p.frame().z()).y.abs() > 0.5,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(ends.len(), 2);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let on_planes = rounded_with(&settings, &body, &[(vec![e], r)]);
            for nets in [&ends[..1], &ends[1..], &ends[..]] {
                let mixed = scx_bodyq::nurbs_twin_of(&body, nets).unwrap().body;
                match (rounded_with(&settings, &mixed, &[(vec![e], r)]), &on_planes) {
                    (Ok(got), Ok(_)) if on => {
                        sound(&got.done.body);
                        let added = vol(&got.done.body) - vol(&mixed);
                        close(added, long * edge_contact_section(r, 1.0), 1e-9);
                    }
                    (
                        Err(InsertError::TooLarge { fits, .. }),
                        Err(InsertError::TooLarge { fits: want, .. }),
                    ) if !on => close(fits, *want, 1e-9),
                    (got, _) => panic!(
                        "floor {floor}, {proofs:?}, {nets:?}: {:?}, on planes {:?}",
                        got.map(|b| vol(&b.done.body) - vol(&mixed)),
                        on_planes.as_ref().map(|b| vol(&b.done.body) - vol(&body)),
                    ),
                }
            }
        }
    }
}

/// Past both inside faces no ball touches: refused on mixed faces as on planes.
#[test]
fn an_l_bracket_past_both_faces_is_refused_however_its_faces_are_written() {
    let (body, e) = l_bracket(5.0, 40.0, 40.0);
    let mut built = Vec::new();
    for (name, nets) in mixes(&body) {
        let mixed = scx_bodyq::nurbs_twin_of(&body, &nets).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if let Ok(got) = rounded_in(proofs, &mixed, &[(vec![e], 36.0)]) {
                let added = vol(&got.done.body) - vol(&mixed);
                built.push(format!("{name} {proofs:?}: added {added}"));
            }
        }
    }
    assert!(built.is_empty(), "{}", built.join("\n"));
}

/// Whether `e` refuses the round by name: the roll on the far edge not built, or a size too
/// large with one that builds.
fn by_name(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::Unrolled {
            why: RollWhy::FarEdge { .. },
            ..
        } | InsertError::TooLarge { .. }
    )
}

/// With geometry promotion disabled (PF6194), on each mix of [`mixes`]: the round either adds
/// `want` and leaves every net a net, or is refused by name. It never rolls on past the far
/// edge, which the crease trim builds where the edge roll is not decided. Answers the mixes
/// built.
fn every_mix_unpromoted(body: &Brep, e: EdgeId, r: f64, want: f64) -> Vec<String> {
    let (mut wrong, mut built) = (Vec::new(), Vec::new());
    for (name, nets) in mixes(body) {
        let mixed = scx_bodyq::nurbs_twin_of(body, &nets).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            match rounded_with(&settings, &mixed, &[(vec![e], r)]) {
                Ok(got) => {
                    let out = &got.done.body;
                    sound(out);
                    let added = vol(out) - vol(&mixed);
                    let kept = nets.iter().all(|&f| {
                        out.face(f)
                            .is_none_or(|f| matches!(f.surface(), Surface::Nurbs(_)))
                    });
                    if (added - want).abs() > 1e-9 * want.max(1.0) || !kept {
                        wrong.push(format!(
                            "{name} {proofs:?}: added {added}, nets kept {kept}"
                        ));
                    }
                    built.push(format!("{name} {proofs:?}"));
                }
                Err(e) if by_name(&e) => {}
                Err(e) => wrong.push(format!("{name} {proofs:?}: {e:?}")),
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "r {r}, want {want}:\n{}",
        wrong.join("\n")
    );
    built
}

/// How many mixes of `body` write one face alone as a net, over both proof modes.
fn alone(body: &Brep) -> usize {
    2 * body.faces().count()
}

/// The rib, promotion disabled: a net on the floor kept or on the side rolled off refuses the
/// round; a net anywhere else (the ends included, which cut the strip themselves) builds it.
#[test]
fn a_round_past_a_rib_s_side_without_promotion_is_right_or_refused() {
    let body = rib(1.0);
    let e = edge_at(&body, Point3::new(1.0, 0.0, 0.0));
    let built = every_mix_unpromoted(&body, e, 1.25, 20.0 * edge_contact_section(1.25, 1.0));
    let only = built.iter().filter(|n| n.starts_with("only")).count();
    assert_eq!(only, alone(&body) - 4, "{built:?}");
}

#[test]
fn a_round_past_a_rib_with_slanted_ends_without_promotion_is_right_or_refused() {
    let (body, e) = slanted_rib();
    let built = every_mix_unpromoted(&body, e, 2.0, 20.0 * edge_contact_section(2.0, 1.0));
    let only = built.iter().filter(|n| n.starts_with("only")).count();
    assert_eq!(only, alone(&body) - 4, "{built:?}");
}

#[test]
fn a_round_past_a_shallow_boss_without_promotion_is_right_or_refused() {
    let (body, e) = shallow_boss();
    every_mix_unpromoted(&body, e, 0.6, shallow_boss_added());
}

#[test]
fn a_round_just_past_an_l_wall_without_promotion_is_right_or_refused() {
    let (body, e) = l_bracket(2.0, 20.0, 10.0);
    every_mix_unpromoted(&body, e, 8.1, 20.0 * edge_contact_section(8.1, 8.0));
}

/// [`l_bracket`] `(2, 20, 10)` with its end at y = 10 a net over x from 0 to `reach` and z from
/// 0 to 10: `y = 10 + 4 ((x - x0) / (reach - x0))^2 ((z - 2) / 8)^2` past `x0` and z = 2, and
/// the plane y = 10 elsewhere, so its L-shaped trim is flat for any `x0` of 2 or more.
fn l_bracket_with_a_bent_end(x0: f64, reach: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let (body, e) = l_bracket(2.0, 20.0, 10.0);
    let end = body
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let g = body.edge(u.record().edge).unwrap();
                [g.start(), g.end()]
                    .iter()
                    .all(|v| (v.point().y - 10.0).abs() < 1e-9)
            })
        })
        .unwrap()
        .id();
    let Surface::Plane(p) = body.face(end).unwrap().surface() else {
        panic!("the bracket's end is a plane");
    };
    let along: Vec3 = p.frame().z().into();
    let knots = |t: f64, l: f64| KnotVector::new(2, vec![0.0, 0.0, 0.0, t, l, l, l]).unwrap();
    // a coordinate's control values are its Greville abscissae; the last basis function alone
    // is ((s - t) / (l - t))^2 past t and zero before it
    let greville = |t: f64, l: f64| [0.0, 0.5 * t, 0.5 * (t + l), l];
    let (xs, zs) = (greville(x0, reach), greville(2.0, 10.0));
    let y = |i: usize, k: usize| if i == 3 && k == 3 { 14.0 } else { 10.0 };
    // x across z points to -y: the parameters are taken in the order the plane's normal has
    let net = if along.y < 0.0 {
        let points = (0..4)
            .flat_map(|i| (0..4).map(move |k| (i, k)))
            .map(|(i, k)| [xs[i], y(i, k), zs[k]])
            .collect();
        NurbsSurface::new(
            knots(x0, reach),
            knots(2.0, 10.0),
            Net::new(4, 4, points).unwrap(),
            None,
        )
    } else {
        let points = (0..4)
            .flat_map(|k| (0..4).map(move |i| (i, k)))
            .map(|(i, k)| [xs[i], y(i, k), zs[k]])
            .collect();
        NurbsSurface::new(
            knots(2.0, 10.0),
            knots(x0, reach),
            Net::new(4, 4, points).unwrap(),
            None,
        )
    }
    .unwrap();
    let mut d = body.into_draft();
    d.face_mut(end).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    d.write_pcurves_fitting(
        end,
        &doc,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, e)
}

/// What the end of [`l_bracket_with_a_bent_end`] bent from x = 2 adds beyond its plane to the
/// round of radius `r`: `4 ((x - 2) / 18)^2 ((z - 2) / 8)^2` over the round's section, along
/// the ball's arc by Simpson's rule.
fn bent_end_adds(r: f64) -> f64 {
    let c = (r * r - (r - 8.0) * (r - 8.0)).sqrt();
    let end = fmath::acos((r - 8.0) / r);
    let f = |p: f64| {
        let z = r * (1.0 - fmath::cos(p));
        let x = c - r * fmath::sin(p);
        x * x * x / (3.0 * 18.0 * 18.0) * (z * z / 64.0) * r * fmath::sin(p)
    };
    let n = 20_000;
    let h = end / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(i)))
        .sum();
    4.0 * (f(0.0) + f(end) + inner) * h / 3.0
}

/// A flat trim on a net that bends beyond it. The net is what the face continues on, so the
/// strip ends on the net: read as the trim's plane it would end short by [`bent_end_adds`].
/// Bent only past the strip (x from 20 on) the net is flat where it cuts, and the plane's
/// answer is the net's. Either way the same with promotion disabled: nothing is read as a plane.
#[test]
fn a_round_past_an_l_wall_ends_on_a_net_that_bends_beyond_its_flat_trim() {
    let r = 9.0;
    let flat = 20.0 * edge_contact_section(r, 8.0);
    let bent = flat + bent_end_adds(r);
    assert!(bent - flat > 1e-2);
    let mut wrong = Vec::new();
    for (x0, reach, want) in [(2.0, 20.0, bent), (20.0, 40.0, flat)] {
        let (body, e) = l_bracket_with_a_bent_end(x0, reach);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for disabled in [false, true] {
                let at = format!("bent from {x0}, {proofs:?}, promotion disabled {disabled}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(disabled);
                match rounded_with(&settings, &body, &[(vec![e], r)]) {
                    Ok(got) => {
                        sound(&got.done.body);
                        let added = vol(&got.done.body) - vol(&body);
                        if (added - want).abs() > 1e-6 {
                            wrong.push(format!("{at}: added {added}, want {want}, flat {flat}"));
                        }
                    }
                    Err(e) => wrong.push(format!("{at}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A budget that runs out anywhere, reading a net's plane included, is the answer: never
/// another route's body, nor a refusal by geometry.
#[test]
fn a_round_past_a_wall_of_nets_short_of_budget_is_exhausted() {
    let (body, e) = l_bracket(2.0, 20.0, 10.0);
    let want = 20.0 * edge_contact_section(8.1, 8.0);
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mixed = scx_bodyq::nurbs_twin_of(&body, &ids).unwrap().body;
    let mut wrong = Vec::new();
    let mut limit = 1_u64;
    let mut halted = 0;
    loop {
        let settings = Settings::new().with_budget(limit);
        match rounded_with(&settings, &mixed, &[(vec![e], 8.1)]) {
            Err(x) if x.kind() == ErrorKind::Exhausted => halted += 1,
            Err(x) => wrong.push(format!("{limit}: {x:?}")),
            Ok(got) => {
                let added = vol(&got.done.body) - vol(&mixed);
                if (added - want).abs() > 1e-9 * want {
                    wrong.push(format!("{limit}: added {added}, want {want}"));
                }
                break;
            }
        }
        limit += 1 + limit / 12;
    }
    assert!(halted > 0);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
