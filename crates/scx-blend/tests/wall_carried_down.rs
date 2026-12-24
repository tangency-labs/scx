// Written for solidcorex. Apache-2.0.
//! Row PF3898: the pin's `wall_carried_down` tests (#30079, solidcraft#29160, point 1 of
//! #24512). A round on the top edges of an arm that run tangentially into the foot of a
//! taller cylinder standing on the arm's top, its contact line still under the cylinder
//! where the edge touching it ends.
//!
//! The body: a cylinder of radius 42 about the z axis, 5 tall, with an arm 2 tall along +x
//! (to x = 60) whose side walls y = +-39 join the cylinder on concave arcs of radius 10,
//! centred at A = (sqrt(303), +-49) (|A| = 52 = 42 + 10), touching it at T = 42 A / 52. The
//! round runs on under the cylinder and ends where it meets the cylinder's wall carried on
//! down through it (`crease::turned_end_wall`).
//!
//! The removed volume, as the pin's tests have it: with `d` the distance in from the edge and
//! `h(d) = r - sqrt(2 r d - d^2)` the height the round takes off, over the arc (about A, at
//! `rho = 10 + d`) the band outside the cylinder ends at
//! `d*(phi) = min(r, -A.e - sqrt((A.e)^2 - |A|^2 + 42^2) - 10)` along `e = (cos phi, sin phi)`,
//! and the arc's part is the integral over `phi` of `H(d*)`, `H(d)` the integral of
//! `h(x) (10 + x)` from 0 to `d`; along the straight edge the band outside the cylinder at `x`
//! ends at `min(r, 39 - sqrt(42^2 - x^2))`, the integral over `x` of `G(that)`, `G(d)` the
//! integral of `h` from 0 to `d`. At radius 1 that is 9.515955459281, which the kernel case
//! `24512-round-arm-rim-runs-under-a-taller-cylinder-past-its-arc` derives in closed form.
//!
//! Not ported: the pin's `a_round_under_a_taller_wall_keeps_its_touch_point_inside_the_wedge`
//! reads the pin's own plan (the wedge and the local models at the touch point), which scx
//! does not build: the region's Boolean is the whole construction here. The pin's second body,
//! `arm_under_a_wall_turning_at_the_touch_point` (the wall's outline turning onto an arc of
//! radius 30 at the touch point, so the touch point is a vertex of four edges), is refused
//! here (`Unrolled ... Chain`) and left out of the placements test; nor is the straight
//! edge picked alone (`CapShort`), which the pin carries on along the arc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const R_BIG: f64 = 42.0;
const RC: f64 = 10.0;
const HALF: f64 = 39.0;
const LEN: f64 = 60.0;
const TOP: f64 = 2.0;
const TALL: f64 = 5.0;

/// The +y arc's centre A = (sqrt(303), 49) and the touch point T = 42 A / 52.
fn centre_touch() -> ([f64; 2], [f64; 2]) {
    let ax = ((R_BIG + RC) * (R_BIG + RC) - (HALF + RC) * (HALF + RC)).sqrt();
    let c = [ax, HALF + RC];
    (
        c,
        [c[0] * R_BIG / (R_BIG + RC), c[1] * R_BIG / (R_BIG + RC)],
    )
}

fn angle(c: [f64; 2], p: [f64; 2]) -> f64 {
    fmath::atan2(p[1] - c[1], p[0] - c[0])
}

fn p2(x: [f64; 2]) -> Point2 {
    Point2::new(x[0], x[1])
}

fn on_circle(c: [f64; 2], radius: f64, a: f64) -> [f64; 2] {
    let (s, co) = fmath::sin_cos(a);
    [c[0] + radius * co, c[1] + radius * s]
}

/// The arm's outline from the -y touch point round to the +y one: the two concave arcs, the
/// side walls and the end.
fn arm_front() -> Vec<Segment> {
    let (c, t) = centre_touch();
    let (lc, lt) = ([c[0], -c[1]], [t[0], -t[1]]);
    vec![
        Segment::Arc {
            centre: p2(lc),
            start: p2(lt),
            end: p2([c[0], -HALF]),
            sense: Sense::Reversed,
        },
        Segment::line(p2([c[0], -HALF]), p2([LEN, -HALF])),
        Segment::line(p2([LEN, -HALF]), p2([LEN, HALF])),
        Segment::line(p2([LEN, HALF]), p2([c[0], HALF])),
        Segment::Arc {
            centre: p2(c),
            start: p2([c[0], HALF]),
            end: p2(t),
            sense: Sense::Reversed,
        },
    ]
}

fn extruded(outline: Vec<Segment>, place: &Frame, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, place, Span::new(mm(0.0), mm(height)), &doc)
        .unwrap()
        .body
}

/// The pin's `arm_under_a_cylinder_proud_by`, placed by `place`: the cylinder's radius
/// `proud` more than the arm's back arc, so a few microns proud (or shy) its wall misses the
/// vertex where the arm's arc touches it by that much, as walls drawn in separate sketches
/// miss theirs.
fn arm_under_a_cylinder_proud_by(proud: f64, place: &Frame) -> Brep {
    let (_, t) = centre_touch();
    let mut outline = arm_front();
    outline.push(Segment::Arc {
        centre: p2([0.0, 0.0]),
        start: p2(t),
        end: p2([t[0], -t[1]]),
        sense: Sense::Forward,
    });
    let arm = extruded(outline, place, TOP);
    let doc = Document::default();
    let cylinder = made::cylinder(place, mm(R_BIG + proud), mm(TALL), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&arm, &cylinder, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edge of `b` nearest `at`.
fn nearest_edge(b: &Brep, at: Point3) -> EdgeId {
    nearest_edge_within(b, at, 1e-6)
}

/// The edge of `b` nearest `at`, its samples within `within` of it.
fn nearest_edge_within(b: &Brep, at: Point3, within: f64) -> EdgeId {
    let gap = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=4096).fold(f64::INFINITY, |least, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
            least.min((curve.point(t) - at).length())
        })
    };
    let (e, d) = b
        .edges()
        .map(|e| (e.id(), gap(&e)))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap();
    assert!(d < within, "no edge near {at:?}: {d}");
    e
}

fn vol(b: &Brep) -> f64 {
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

/// The arm's +y top arc (to T) and its straight top edge, placed by `place`.
fn arc_and_line(b: &Brep, place: &Frame) -> [EdgeId; 2] {
    let (c, t) = centre_touch();
    let at = |q: [f64; 2]| place.to_world(Point3::new(q[0], q[1], TOP));
    let arc = nearest_edge(b, at(on_circle(c, RC, 0.5 * (-PI / 2.0 + angle(c, t)))));
    let line = nearest_edge(b, at([0.5 * (c[0] + LEN), HALF]));
    [arc, line]
}

fn ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn rounded(b: &Brep, edges: &[EdgeId], r: f64) -> Brep {
    let out = with_cx(|cx| blend(b, &[ask(edges, r)], cx))
        .unwrap()
        .done
        .body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    out
}

/// [`rounded`] under `proofs`.
fn rounded_in(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(b, &[ask(edges, r)], &mut cx).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    out
}

/// The removed volume of the module docs at radius `r`.
fn closed_form(r: f64) -> f64 {
    let (c, t) = centre_touch();
    let i_sqrt = |y: f64| {
        let q = (r * r - y * y).max(0.0).sqrt();
        0.5 * (y * q + r * r * fmath::asin((y / r).clamp(-1.0, 1.0)))
    };
    let f = |y: f64| {
        let q = (r * r - y * y).max(0.0).sqrt();
        r * ((RC + r) * y - y * y / 2.0) - ((RC + r) * i_sqrt(y) + q * q * q / 3.0)
    };
    let g = |y: f64| r * y - i_sqrt(y);
    let simpson = |from: f64, to: f64, h: &dyn Fn(f64) -> f64| {
        let steps = 4000_u32;
        let mut sum = 0.0;
        for i in 0..=steps {
            let x = from + (to - from) * f64::from(i) / f64::from(steps);
            let weight = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += weight * h(x);
        }
        (to - from).abs() / f64::from(steps) / 3.0 * sum
    };
    let depth = |phi: f64| {
        let (s, co) = fmath::sin_cos(phi);
        let along = c[0] * co + c[1] * s;
        let disc = along * along - (c[0] * c[0] + c[1] * c[1] - R_BIG * R_BIG);
        if disc <= 0.0 {
            r
        } else {
            (-along - disc.sqrt() - RC).clamp(0.0, r)
        }
    };
    let over_arc = simpson(-PI / 2.0, angle(c, t), &|phi| f(r) - f(r - depth(phi)));
    // along the straight edge: under the cylinder up to x = sqrt(42^2 - (39 - r)^2)
    let out = (R_BIG * R_BIG - (HALF - r) * (HALF - r)).sqrt();
    if out <= c[0] {
        return over_arc + (1.0 - PI / 4.0) * r * r * (LEN - c[0]);
    }
    let under = simpson(c[0], out, &|x| {
        let d = (HALF - (R_BIG * R_BIG - x * x).max(0.0).sqrt()).clamp(0.0, r);
        g(r) - g(r - d)
    });
    over_arc + under + (1.0 - PI / 4.0) * r * r * (LEN - out)
}

/// The pin's
/// `a_round_whose_contact_line_stays_under_the_taller_wall_past_the_last_edge_ends_on_it`:
/// the round of radius 1 on the arc and the straight edge runs on under the cylinder for
/// 21.97 degrees about A, more than the arc's 19.56; its contact line on the top comes out
/// from under the cylinder 0.48 along the straight edge. The arc's region and the straight
/// edge's are both taken less the cylinder's solid (`crease::carry_wall_on`).
///
/// The pin's second half, the straight edge picked alone (carried on along the arc to the
/// touch point, the same round), is not taken here: scx answers `CapShort` there, as before.
#[test]
fn a_round_whose_contact_line_stays_under_the_taller_wall_past_the_last_edge_ends_on_it() {
    let want = closed_form(1.0);
    assert!((want - 9.515_955_459_281).abs() < 1e-6, "{want}");
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let edges = arc_and_line(&body, &Frame::WORLD);
    let out = rounded(&body, &edges, 1.0);
    let removed = vol(&body) - vol(&out);
    assert!((removed - want).abs() < 1e-6, "{removed} against {want}");
    // the two rounds and the cylinder's wall carried down beside them
    assert_eq!(out.faces().count(), body.faces().count() + 2);
}

/// Row PF4759 (24512-round-arm-rim-runs-under-a-taller-cylinder-past-its-arc #5): under
/// `Proofs::Sample` the sampled judgement of the arc's rail (the pin's executive judgement,
/// `crate::off_judge`) reads it nowhere on the arm's top, nearest the cylinder's concave
/// foot, and refused the round as into the material; the pin reads the round ending under the
/// taller wall before its executives run (`wall_carried_down::may_apply`, `ground_of`) and
/// builds it, as Prove does here. Every mode builds the closed form.
#[test]
fn a_round_under_a_taller_wall_builds_under_every_proofs_mode() {
    let want = closed_form(1.0);
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let edges = arc_and_line(&body, &Frame::WORLD);
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let out = rounded_in(&body, &edges, 1.0, proofs);
        let removed = vol(&body) - vol(&out);
        assert!(
            (removed - want).abs() < 1e-6,
            "{proofs:?}: {removed} against {want}"
        );
    }
}

/// The pin's `a_round_whose_contact_line_comes_out_within_the_touching_edge_is_the_executives_own`:
/// at radius 0.5 the contact line comes out from under the cylinder on the arc (y = 38.5 at
/// x = 16.79, short of the arc's end at 17.41), so only the arc's region meets the cylinder's
/// solid; the band along the straight edge is whole. Also at 0.3, which was built before (the
/// rail on the arm's top clear of the cylinder at the arc's end).
#[test]
fn a_round_whose_contact_line_comes_out_within_the_touching_edge_is_the_executives_own() {
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let before = vol(&body);
    let edges = arc_and_line(&body, &Frame::WORLD);
    for r in [0.5, 0.3] {
        let want = closed_form(r);
        let out = rounded(&body, &edges, r);
        let removed = before - vol(&out);
        assert!(
            (removed - want).abs() < 1e-9,
            "r {r}: {removed} against {want}"
        );
        assert_eq!(out.faces().count(), body.faces().count() + 2, "r {r}");
    }
}

/// The pin's `a_round_under_a_taller_wall_builds_wherever_the_part_is_placed`: the body turned
/// about the cylinder's axis and moved, at twelve placements, every one built and valid,
/// taking off the closed form's 9.515955459281 to 1e-6.
#[test]
fn a_round_under_a_taller_wall_builds_wherever_the_part_is_placed() {
    let want = closed_form(1.0);
    for i in 0..12_u32 {
        let turn = 0.1 + 0.27 * f64::from(i);
        let (s, c) = fmath::sin_cos(turn);
        let shift = Point3::new(
            3.7 * f64::from(i % 5) - 7.1,
            2.3 * f64::from(i % 7) - 5.3,
            0.9 * f64::from(i % 3),
        );
        let place = Frame::new(shift, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let body = arm_under_a_cylinder_proud_by(0.0, &place);
        let edges = arc_and_line(&body, &place);
        let removed = vol(&body) - vol(&rounded(&body, &edges, 1.0));
        assert!((removed - want).abs() < 1e-6, "placement {i}: {removed}");
    }
}

/// The pin's `a_round_under_a_taller_wall_that_misses_the_touch_vertex_by_microns_builds`: the
/// cylinder's radius 3e-6 more, then less, than the arm's back arc, as on the reporter's part
/// (walls drawn in separate sketches): the round builds, valid, its removed volume the closed
/// form's to within what 3e-6 of wall moves it.
#[test]
fn a_round_under_a_taller_wall_that_misses_the_touch_vertex_by_microns_builds() {
    for proud in [3e-6, -3e-6] {
        let body = arm_under_a_cylinder_proud_by(proud, &Frame::WORLD);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "proud {proud}: {report:?}");
        let edges = arc_and_line(&body, &Frame::WORLD);
        let removed = vol(&body) - vol(&rounded(&body, &edges, 1.0));
        assert!(
            (removed - 9.515_955_459_281).abs() < 1e-4,
            "proud {proud}: {removed}"
        );
    }
}

/// The pin's `a_round_under_a_taller_wall_that_runs_out_of_fuel_says_so`: a budget that runs
/// out while the round is built is told so, wherever it runs out: every limit gives the
/// round or [`ErrorKind::Exhausted`], never a size refusal. The limits double from 1000
/// units until the round builds.
#[test]
fn a_round_under_a_taller_wall_that_runs_out_of_fuel_says_so() {
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let edges = arc_and_line(&body, &Frame::WORLD);
    let (mut out, mut limit) = (0, 1000_u64);
    loop {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_budget(limit),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend(&body, &[ask(&edges, 1.0)], &mut cx) {
            Ok(_) => break,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "limit {limit}: {e:?}");
                out += 1;
            }
        }
        assert!(limit < 1 << 40, "no limit builds the round");
        limit *= 2;
    }
    assert!(out > 0);
}

/// The arm (the arm's outline closed by its back arc on the 42 circle) with `wall` stood on
/// it (union), in world placement.
fn arm_with(wall: &Brep) -> Brep {
    let (_, t) = centre_touch();
    let mut outline = arm_front();
    outline.push(Segment::Arc {
        centre: p2([0.0, 0.0]),
        start: p2(t),
        end: p2([t[0], -t[1]]),
        sense: Sense::Forward,
    });
    let arm = extruded(outline, &Frame::WORLD, TOP);
    with_cx(|cx| boolean(&arm, wall, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A D-shaped wall: the 42 cylinder from `a0` (degrees) round to 250 degrees, closed by its
/// tangent at `a0` running 3 on clockwise and the line back to 250 degrees. The plane stands
/// over part of the band where the round meets the cylinder's solid near the touch point.
fn d_wall(a0: f64) -> Brep {
    let a0 = a0 * PI / 180.0;
    let p0 = on_circle([0.0, 0.0], R_BIG, a0);
    let (s, c) = fmath::sin_cos(a0);
    let q = [p0[0] + 3.0 * s, p0[1] - 3.0 * c];
    let w = on_circle([0.0, 0.0], R_BIG, 250.0 * PI / 180.0);
    extruded(
        vec![
            Segment::line(p2(q), p2(p0)),
            Segment::Arc {
                centre: p2([0.0, 0.0]),
                start: p2(p0),
                end: p2(w),
                sense: Sense::Forward,
            },
            Segment::line(p2(w), p2(q)),
        ],
        &Frame::WORLD,
        TALL,
    )
}

fn cylinder_wall(radius: f64, tall: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&Frame::WORLD, mm(radius), mm(tall), &doc)
        .unwrap()
        .body
}

/// Row PF4003 (after PF3898's wall guard): a D-wall, the 42 cylinder running on as its tangent
/// plane from `a0`, has the plane over part of the band where the round meets the cylinder's
/// solid near the touch point, so the cylinder's face does not cover it and the infinite
/// cylinder's solid would undercut the plane (5e-3 over the truth at a0 68.5, r 1). The wall's
/// real foot is carried down instead, the pin's `P` (`crease::carried_foot`): at radius 1 the
/// arc and the straight edge take off the pin's own volumes (22ba5d37ce), 9.510652280 at a0
/// 68.5 and 9.515551573 at 67, and the arc alone 0.786665711 and 0.791550683. At radius 0.5
/// the pin refuses (`TooLarge`); scx builds, Full clean, short of the cylinder's closed form by
/// what the plane keeps (2.6e-4 at a0 68.5; a numeric truth over the D's foot agrees to the
/// 1.5e-5 it reads over the closed form on the whole cylinder).
#[test]
fn a_round_whose_wall_runs_on_as_a_plane_over_the_band_carries_the_walls_foot() {
    for (a0, both, alone) in [
        (68.5, 9.510_652_280, 0.786_665_711),
        (67.0, 9.515_551_573, 0.791_550_683),
    ] {
        let body = arm_with(&d_wall(a0));
        let before = vol(&body);
        let edges = arc_and_line(&body, &Frame::WORLD);
        let removed = before - vol(&rounded(&body, &edges, 1.0));
        assert!(
            (removed - both).abs() < 1e-8,
            "a0 {a0}: {removed} against the pin's {both}"
        );
        let removed = before - vol(&rounded(&body, &edges[..1], 1.0));
        assert!(
            (removed - alone).abs() < 1e-8,
            "a0 {a0} alone: {removed} against the pin's {alone}"
        );
        let removed = before - vol(&rounded(&body, &edges, 0.5));
        let cyl = closed_form(0.5);
        assert!(
            removed < cyl && removed > cyl - 1e-3,
            "a0 {a0} r 0.5: {removed} against {cyl}"
        );
    }
}

/// A cylinder of radius 41.9 stands inside the arm's back arc (rows PF3898 and PF6951): the face
/// at the touch point is the arm's own side face (0 to 2 high), and a ring of the top 0.1 wide
/// runs on past it, between that side and the wall's foot.
///
/// At radius 1 the round stops on the wall carried down, as the round of the same arm with no
/// wall cut off there: it takes `1 - sqrt(1 - (1 - d)^2)`, `d` from the edge, over the band
/// `d < 1` outside the radius 41.9. That is 9.643939079849 beside the two edges (Simpson's rule
/// about the arc's centre and along the line; with 42 for 41.9 it gives [`closed_form`]) and
/// 0.127979628108 where the arc runs on past the touch point to the radius 42, as it does on the
/// arm alone (10.262915870 there, of which 9.889437732 beside the edges). At radius 0.5 the end
/// on the arm's side is not built, and is refused, not cut short.
#[test]
fn a_round_beside_the_arms_own_side_stops_on_the_wall_or_is_refused() {
    let body = arm_with(&cylinder_wall(41.9, TALL));
    let edges = arc_and_line(&body, &Frame::WORLD);
    let took = vol(&body) - vol(&rounded(&body, &edges, 1.0));
    let truth = 9.643_939_079_849 + 0.127_979_628_108;
    assert!((took - truth).abs() < 1e-7, "{took}, not {truth}");
    let e = with_cx(|cx| blend(&body, &[ask(&edges, 0.5)], cx)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
}

/// Row PF3898's wall guard (12-14) keeps the whole walls: a taller cylinder (50 high) takes off
/// the closed form's 9.515955459281 at radius 1, and cylinders a little wider than the back
/// arc (42.05, 42.1, 42.3, the round's end crossing the wall) still build, valid.
#[test]
fn a_round_under_a_whole_cylinder_wall_still_builds_with_the_guard() {
    let body = arm_with(&cylinder_wall(R_BIG, 50.0));
    let edges = arc_and_line(&body, &Frame::WORLD);
    let removed = vol(&body) - vol(&rounded(&body, &edges, 1.0));
    assert!((removed - closed_form(1.0)).abs() < 1e-6, "{removed}");
    let (c, t) = centre_touch();
    let at = |q: [f64; 2]| Point3::new(q[0], q[1], TOP);
    for rw in [42.05, 42.1, 42.3] {
        let body = arm_with(&cylinder_wall(rw, TALL));
        // the arc's point a quarter of the way along, clear of the wider wall (the arc's
        // samples there are 1e-3 apart)
        let arc = on_circle(c, RC, -PI / 2.0 + 0.25 * (angle(c, t) + PI / 2.0));
        let edges = [
            nearest_edge_within(&body, at(arc), 1e-3),
            nearest_edge(&body, at([0.5 * (c[0] + LEN), HALF])),
        ];
        for r in [0.5, 1.0] {
            let out = rounded(&body, &edges, r);
            assert!(vol(&out) < vol(&body), "rw {rw} r {r}");
        }
    }
}

/// Row PF3983: the arc alone (the straight edge not asked) at radius `r`, the arc's round
/// run on past its end `J = (sqrt(303), 39)`, where the straight edge continues it and the
/// round run on leaves the part through the side wall `y = 39` (the pin's End on the end
/// face, tangency-labs/solidcore#2656). Over the arc the band is [`closed_form`]'s; past `J`,
/// turned on by `phi` beyond `-pi/2` about `A`, a band point at `d` from the edge lies at
/// `y = 49 - (10 + d) cos(phi + pi/2)`, in the part (`y <= 39`) for `d >= 10 / cos - 10`,
/// up to `phi + pi/2 = acos(10 / (10 + r))` where the whole section has left it. Under the
/// cylinder (from `d*(phi)` of [`closed_form`] in) the part stays, there as over the arc.
fn arc_alone(r: f64) -> f64 {
    let (c, t) = centre_touch();
    let i_sqrt = |y: f64| {
        let q = (r * r - y * y).max(0.0).sqrt();
        0.5 * (y * q + r * r * fmath::asin((y / r).clamp(-1.0, 1.0)))
    };
    let f = |y: f64| {
        let q = (r * r - y * y).max(0.0).sqrt();
        r * ((RC + r) * y - y * y / 2.0) - ((RC + r) * i_sqrt(y) + q * q * q / 3.0)
    };
    // the integral of h(x) (10 + x) over x from 0 to d
    let band = |d: f64| f(r) - f(r - d);
    let simpson = |from: f64, to: f64, h: &dyn Fn(f64) -> f64| {
        let steps = 4000_u32;
        let mut sum = 0.0;
        for i in 0..=steps {
            let x = from + (to - from) * f64::from(i) / f64::from(steps);
            let weight = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += weight * h(x);
        }
        (to - from).abs() / f64::from(steps) / 3.0 * sum
    };
    let depth = |phi: f64| {
        let (s, co) = fmath::sin_cos(phi);
        let along = c[0] * co + c[1] * s;
        let disc = along * along - (c[0] * c[0] + c[1] * c[1] - R_BIG * R_BIG);
        if disc <= 0.0 {
            r
        } else {
            (-along - disc.sqrt() - RC).clamp(0.0, r)
        }
    };
    let over_arc = simpson(-PI / 2.0, angle(c, t), &|phi| band(depth(phi)));
    let run = fmath::acos(RC / (RC + r));
    // past J the band runs on to the part's side wall, less what still lies under the
    // cylinder (its foot carried down, row PF4012: from `depth` in, at radius 0.78 and more)
    let past = simpson(0.0, run, &|a| {
        let inside = RC / fmath::cos(a) - RC;
        let under = depth(a - PI / 2.0);
        if inside >= under {
            0.0
        } else {
            band(under) - band(inside)
        }
    });
    over_arc + past
}

/// Row PF3983: the round on the arc alone runs on past its tangent end J into the straight
/// edge's corner until it leaves the part, as the pin's End on the end face runs it on: at
/// radius 0.3 it takes off 0.068435371 and at 0.5 0.192644546, the pin's own volumes (its
/// `blend` on the arc alone) and the closed form of [`arc_alone`]. Before, the region was cut
/// on the side wall's plane `y = 39`, which touches the arc at J, keeping the arc's middle
/// side: the round tapered to nothing at J and took off 0.028344 and 0.056719.
#[test]
fn a_round_on_the_arc_alone_runs_on_past_its_tangent_end_out_of_the_part() {
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let before = vol(&body);
    let [arc, _] = arc_and_line(&body, &Frame::WORLD);
    for (r, pin) in [(0.3, 0.068_435_371), (0.5, 0.192_644_546)] {
        let want = arc_alone(r);
        assert!(
            (want - pin).abs() < 1e-9,
            "r {r}: {want} against the pin's {pin}"
        );
        let out = rounded(&body, &[arc], r);
        let removed = before - vol(&out);
        assert!(
            (removed - want).abs() < 1e-9,
            "r {r}: {removed} against {want}"
        );
        assert_eq!(out.faces().count(), body.faces().count() + 1, "r {r}");
    }
}

/// Row PF4012: the arc alone at radius 0.8 to 1, where its section at J still reaches under
/// the cylinder (from d = 0.78 in) and no round is asked on the straight edge there: the
/// round run on past J out of the part (row PF3983) is taken less the cylinder's solid with
/// the rest of the region (`crease::carry_wall_on`), as the pin's `F = B - (R \ P)` takes
/// its round run on less the wall's foot. [`arc_alone`] at each radius, and the pin's own
/// volumes (its `blend` on the arc alone, 22ba5d37ce). Main refused these `Crowded`.
#[test]
fn a_round_on_the_arc_alone_still_under_the_wall_at_its_end_runs_on_less_the_wall() {
    let body = arm_under_a_cylinder_proud_by(0.0, &Frame::WORLD);
    let before = vol(&body);
    let [arc, _] = arc_and_line(&body, &Frame::WORLD);
    for (r, pin) in [
        (0.8, 0.501_657_165),
        (0.9, 0.638_239_247),
        (1.0, 0.791_951_425),
    ] {
        let want = arc_alone(r);
        assert!(
            (want - pin).abs() < 1e-8,
            "r {r}: {want} against the pin's {pin}"
        );
        let out = rounded(&body, &[arc], r);
        let removed = before - vol(&out);
        assert!(
            (removed - want).abs() < 1e-8,
            "r {r}: {removed} against {want}"
        );
    }
}

/// The arm under the 42 cylinder with its +y straight top edge split at `splits` past A's x
/// (each a vertex of two edges where the side wall y = 39 stays one face), placed by `place`.
fn arm_split(splits: &[f64], place: &Frame) -> Brep {
    let (c, t) = centre_touch();
    let mut outline = arm_front();
    // the straight top edge, from the end back to J, cut at each split
    let mut xs = vec![LEN];
    let mut cuts: Vec<f64> = splits.iter().map(|s| c[0] + s).collect();
    cuts.sort_by(|a, b| b.total_cmp(a));
    xs.extend(cuts);
    xs.push(c[0]);
    let lines: Vec<Segment> = xs
        .windows(2)
        .map(|w| Segment::line(p2([w[0], HALF]), p2([w[1], HALF])))
        .collect();
    outline.splice(3..4, lines);
    outline.push(Segment::Arc {
        centre: p2([0.0, 0.0]),
        start: p2(t),
        end: p2([t[0], -t[1]]),
        sense: Sense::Forward,
    });
    let arm = extruded(outline, place, TOP);
    let doc = Document::default();
    let cylinder = made::cylinder(place, mm(R_BIG), mm(TALL), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&arm, &cylinder, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Row PF4004: the straight top edge split while its round is still under the cylinder, the
/// arc and every piece picked. Where the side wall stays one face across a split, the split
/// is a vertex of two edges, refused `Crowded` before; and the wall is carried on from piece
/// to piece until a piece's section at its far end is clear of it (`crease::carry_straight`),
/// as the pin's chain takes the whole round less the wall's foot. At radius 1 and 1.5 each
/// takes off the unsplit closed form, the pin's own 9.515955459 and 21.231950789 (22ba5d37ce,
/// every split), also under a tilted placement (which the review saw refused).
#[test]
fn a_round_under_the_wall_along_a_split_straight_edge_carries_the_wall_on() {
    let tilt = {
        let z = Vec3::new(1.0, 2.0, 3.0);
        Frame::new(
            Point3::new(3.0, -7.0, 11.0),
            z * (1.0 / z.length()),
            Vec3::new(0.3, 1.0, -0.2),
        )
        .unwrap()
    };
    let cases: [(&[f64], &Frame); 5] = [
        (&[0.2], &Frame::WORLD),
        (&[0.2, 0.4], &Frame::WORLD),
        (&[0.1, 0.2, 0.35], &Frame::WORLD),
        (&[1.0], &Frame::WORLD),
        (&[0.2, 0.4], &tilt),
    ];
    let (c, _) = centre_touch();
    for (splits, place) in cases {
        let body = arm_split(splits, place);
        let before = vol(&body);
        let at = |q: [f64; 2]| place.to_world(Point3::new(q[0], q[1], TOP));
        let (_, t) = centre_touch();
        let arc = nearest_edge(&body, at(on_circle(c, RC, 0.5 * (-PI / 2.0 + angle(c, t)))));
        let mut xs = vec![c[0]];
        xs.extend(splits.iter().map(|s| c[0] + s));
        xs.push(LEN);
        let mut edges = vec![arc];
        edges.extend(xs.windows(2).map(|w| {
            // the long piece's samples are 1e-2 apart
            nearest_edge_within(&body, at([0.5 * (w[0] + w[1]), HALF]), 1e-2)
        }));
        for (r, pin) in [(1.0, 9.515_955_459), (1.5, 21.231_950_789)] {
            let want = closed_form(r);
            assert!(
                (want - pin).abs() < 1e-6,
                "r {r}: {want} against the pin's {pin}"
            );
            let removed = before - vol(&rounded(&body, &edges, r));
            assert!(
                (removed - want).abs() < 1e-6,
                "splits {splits:?} r {r}: {removed} against {want}"
            );
        }
    }
}
