// Written for solidcorex. Apache-2.0.
//! A convex edge chamfered wider than the short face beside it, whose far side is concave (row
//! `PF7856`, the pin's `rim_run_out`): a low boss's top rim, a shallow counterbore's rim, a low
//! step's top edge. What lies past that far side is the part's own floor: the chamfer never cuts
//! into it.
//!
//! In the section, `a` along the kept face and `b` down the short one, `h` high, `b > h`: at `u`
//! from the wall the chamfer is `b (1 - u / a)` deep. Rolled past the far side
//! ([`EdgeOverflow::RollPast`]) it takes that down to the floor; under the default a rim's is
//! refused until it can keep the far side (row `PF7858`); keeping the far side it is the line to it, `h (1 - u / a)` deep. Turned about the axis
//! at radius `R -+ u`, integrated in closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, WallFoot, blend_with,
};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Plane, Surface};

use crate::sc::{arc, block, cut, cylinder, edge_at, extrude_xy, line, mm, union, vol, with_cx};

/// The integrals over `u` of the depth and of the depth times `u`.
fn section(h: f64, a: f64, b: f64, keep: bool) -> [f64; 2] {
    if keep {
        return [h * a / 2.0, h * a * a / 6.0];
    }
    // the floor to `c`, the line past it
    let c = a * (1.0 - h / b);
    let line = |u: f64| {
        [
            b * (u - u * u / (2.0 * a)),
            b * (u * u / 2.0 - u * u * u / (3.0 * a)),
        ]
    };
    let (at_a, at_c) = (line(a), line(c));
    [
        h * c + at_a[0] - at_c[0],
        h * c * c / 2.0 + at_a[1] - at_c[1],
    ]
}

fn chamfered(
    b: &Brep,
    e: EdgeId,
    size: Chamfer,
    over: EdgeOverflow,
    wall_foot: WallFoot,
) -> Result<Brep, String> {
    chamfer(b, e, size, over, wall_foot).map_err(|e| format!("refused: {e:.200}"))
}

fn chamfer(
    b: &Brep,
    e: EdgeId,
    size: Chamfer,
    over: EdgeOverflow,
    wall_foot: WallFoot,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    let options = BlendOptions {
        edge_overflow: over,
        wall_foot,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &options, cx)).map(|d| d.done.body)
}

fn flat_beside(b: &Brep, e: EdgeId) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
                && f.uses().any(|u| u.record().edge == e)
        })
        .unwrap()
        .id()
}

/// The part, its edge and what the chamfer takes for a section's two integrals.
type Part = (&'static str, Brep, EdgeId, fn([f64; 2]) -> f64);

fn parts(h: f64) -> Vec<Part> {
    let up = [0.0, 0.0, 1.0];
    let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let boss = union(&plate, &cylinder([0.0, 0.0, 10.0], up, 5.0, h));
    let bore = cut(&plate, &cylinder([0.0, 0.0, 10.0 - h], up, 5.0, h + 1.0));
    // half the boss, its rim an open arc that ends on a face through the axis
    let half = vec![
        arc([0.0, 0.0], 5.0, -PI / 2.0, PI),
        line([0.0, 5.0], [0.0, -5.0]),
    ];
    let half = union(&plate, &extrude_xy(half, vec![], 10.0, 10.0 + h));
    let step = union(&plate, &block([-10.0, 0.0, 10.0], [20.0, 10.0, h]));
    let at = |b: &Brep, p: [f64; 3]| edge_at(b, p);
    vec![
        (
            "boss",
            boss.clone(),
            at(&boss, [0.0, 5.0, 10.0 + h]),
            |[s, m]| 2.0 * PI * (5.0 * s - m),
        ),
        (
            "counterbore",
            bore.clone(),
            at(&bore, [0.0, 5.0, 10.0]),
            |[s, m]| 2.0 * PI * (5.0 * s + m),
        ),
        (
            "half a boss",
            half.clone(),
            at(&half, [5.0, 0.0, 10.0 + h]),
            |[s, m]| PI * (5.0 * s - m),
        ),
        (
            "step",
            step.clone(),
            at(&step, [0.0, 0.0, 10.0 + h]),
            |[s, _]| 20.0 * s,
        ),
    ]
}

#[test]
fn a_chamfer_wider_than_the_short_face_beside_it_stops_at_the_floor() {
    let mut wrong = Vec::new();
    for (h, a, b) in [
        (0.2, 1.0, 1.0),
        (0.5, 2.0, 2.0),
        (1.0, 1.01, 1.01),
        (0.5, 1.0, 2.0),
        (0.5, 2.0, 1.0),
    ] {
        for (what, body, e, turned) in parts(h) {
            // cut under the foot, the whole triangle goes, into the floor (the owner's d7)
            let whole = turned([a * b / 2.0, a * a * b / 6.0]);
            let [kept, rolled] = [true, false].map(|k| turned(section(h, a, b, k)));
            for (over, foot, takes) in [
                (EdgeOverflow::KeepEdges, WallFoot::Stop, rolled),
                (EdgeOverflow::RollPast, WallFoot::Stop, rolled),
                (EdgeOverflow::KeepEdges, WallFoot::CutUnder, whole),
                (EdgeOverflow::RollPast, WallFoot::CutUnder, whole),
            ] {
                let size = if a == b {
                    Chamfer::Equal(mm(a))
                } else {
                    Chamfer::Distances {
                        first: mm(a),
                        second: mm(b),
                        along: flat_beside(&body, e),
                    }
                };
                let case = format!("{what} h {h} chamfer {a} x {b} {over:?} {foot:?}");
                // the blend that keeps a rim's far edge is row PF7858's: refused till then, the size
                // that fits named
                let refused =
                    what != "step" && (over, foot) == (EdgeOverflow::KeepEdges, WallFoot::Stop);
                match chamfered(&body, e, size, over, foot) {
                    Err(e) if refused && e.contains("too large; it builds up to") => {}
                    Ok(_) if refused => wrong.push(format!("{case}: built")),
                    Err(e) => wrong.push(format!("{case}: {e}")),
                    Ok(o) => {
                        let took = vol(&body) - vol(&o);
                        let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                        let clean = report.is_clean() && report.class == Class::Solid;
                        println!("{case}: took {took}, not kept {kept}, clean {clean}");
                        if !clean || (took - takes).abs() > 1e-8 {
                            wrong.push(format!("{case}: took {took}, not {takes}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same parts written as nets: the step is cut the same. A rim's foot is read only where its
/// circle and its faces are exact, so a net's is refused with the size that fits, never cut into
/// the floor.
#[test]
fn a_chamfer_past_a_short_net_face_stops_at_the_floor_or_is_refused() {
    let mut wrong = Vec::new();
    for (what, body, e, turned) in parts(0.2) {
        let p = match body.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => unreachable!(),
        };
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let e = edge_at(&net, [p.x, p.y, p.z]);
        let rolled = turned(section(0.2, 1.0, 1.0, false));
        let size = Chamfer::Equal(mm(1.0));
        match chamfered(&net, e, size, EdgeOverflow::RollPast, WallFoot::Stop) {
            Err(e) if what != "step" && e.contains("too large; it builds up to 0.1") => {}
            Err(e) => wrong.push(format!("net {what}: {e}")),
            Ok(o) => {
                let took = vol(&net) - vol(&o);
                if (took - rolled).abs() > 1e-6 {
                    wrong.push(format!("net {what}: took {took}, not {rolled}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A chamfer wider than the boss itself, its foot on the top past the axis: nothing is left to
/// roll on, and it is refused, the limit named.
#[test]
fn a_chamfer_past_the_axis_of_a_low_boss_is_refused() {
    let (_, body, e, _) = parts(0.2).remove(0);
    for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let made = chamfered(&body, e, Chamfer::Equal(mm(6.0)), over, WallFoot::Stop);
        let why = made.map(|b| vol(&body) - vol(&b)).unwrap_err();
        assert!(
            why.contains("the geometry limits the radius to 5 mm"),
            "{over:?}: {why}"
        );
    }
}

/// A ledge narrower than the chamfer reaches along it: a disc of radius 5 with a post of radius
/// 4.8 standing on it, the disc's rim chamfered. Rolled past, the chamfer stops on the post, a
/// floor along the axis, with the section's two sides exchanged: at `u` from the rim, up to the
/// ledge's width `w`, it is `b (1 - u / a)` deep.
#[test]
fn a_chamfer_wider_than_the_ledge_beside_it_stops_at_the_post() {
    let (r, w) = (5.0, 0.2);
    let up = [0.0, 0.0, 1.0];
    let body = union(
        &cylinder([0.0; 3], up, r, 10.0),
        &cylinder([0.0, 0.0, 9.0], up, r - w, 4.0),
    );
    let e = edge_at(&body, [0.0, r, 10.0]);
    let along = flat_beside(&body, e);
    let mut wrong = Vec::new();
    for (a, b) in [(1.0, 1.0), (1.0, 2.0), (2.0, 1.0), (0.5, 1.5)] {
        // the depth and the depth times `u`, over the ledge
        let depth = b * (w - w * w / (2.0 * a));
        let moment = b * (w * w / 2.0 - w * w * w / (3.0 * a));
        let takes = TAU * (r * depth - moment);
        let size = Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along,
        };
        match chamfered(&body, e, size, EdgeOverflow::RollPast, WallFoot::Stop) {
            Err(e) => wrong.push(format!("{a} x {b}: {e}")),
            Ok(o) => {
                let took = vol(&body) - vol(&o);
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                let clean = report.is_clean() && report.class == Class::Solid;
                if !clean || (took - takes).abs() > 1e-8 {
                    wrong.push(format!(
                        "{a} x {b}: took {took}, not {takes}, clean {clean}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A boss of radius `r`, 0.2 high over its centre, on a round plate whose top leans by `lean`
/// about the x axis: the boss's foot is a circle of the plate's own frame, its rim square to the
/// boss.
fn boss_on_a_leaning_plate(r: f64, lean: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let solid = d.add_shell(ShellRecord::new(region)).unwrap();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let leant = Vec3::new(0.0, -fmath::sin(lean), fmath::cos(lean));
    let at = |z: Vec3, h: f64| Frame::new(Point3::ORIGIN + z * h, z, x).unwrap();
    let circle = |d: &mut Draft, f: Frame, r: f64| {
        let p = f.origin() + x * r;
        let v = d.add_vertex(VertexRecord::new(p)).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap()),
            interval: Extent1d::new(0.0, TAU).unwrap(),
        };
        (d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap(), v, p)
    };
    let seam =
        |d: &mut Draft, low: (EdgeId, VertexId, Point3), high: (EdgeId, VertexId, Point3)| {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(low.2, high.2 - low.2).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [low.1, high.1])).unwrap()
        };
    let wide = 1.5 * r;
    let (cap, floor, base) = (at(up, 0.2), at(leant, 0.0), at(leant, -10.0));
    let rim = circle(&mut d, cap, r);
    let foot = circle(&mut d, floor, r);
    let edge = circle(&mut d, floor, wide);
    let under = circle(&mut d, base, wide);
    let (boss_seam, plate_seam) = (seam(&mut d, foot, rim), seam(&mut d, under, edge));
    let side = |low: EdgeId, s: EdgeId, high: EdgeId| {
        vec![vec![
            (low, Sense::Forward),
            (s, Sense::Forward),
            (high, Sense::Reversed),
            (s, Sense::Reversed),
        ]]
    };
    let down = Frame::new(base.origin(), -leant, x).unwrap();
    let faces = [
        (
            Surface::Plane(Plane::new(cap)),
            vec![vec![(rim.0, Sense::Forward)]],
        ),
        (
            Surface::Cylinder(Cylinder::new(at(up, 0.0), mm(r), Sense::Forward).unwrap()),
            side(foot.0, boss_seam, rim.0),
        ),
        (
            Surface::Plane(Plane::new(floor)),
            vec![
                vec![(edge.0, Sense::Forward)],
                vec![(foot.0, Sense::Reversed)],
            ],
        ),
        (
            Surface::Cylinder(Cylinder::new(base, mm(wide), Sense::Forward).unwrap()),
            side(under.0, plate_seam, edge.0),
        ),
        (
            Surface::Plane(Plane::new(down)),
            vec![vec![(under.0, Sense::Reversed)]],
        ),
    ];
    for (surface, loops) in faces {
        let (records, _) = d
            .fitted_loops(
                &surface,
                &loops,
                &[],
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        d.add_face(FaceRecord::new(surface, [outside, solid], records))
            .unwrap();
    }
    d.finish(&doc).expect("a closed body").0
}

/// The foot and the floor are about the rim's axis as lengths, not only as directions: at a radius
/// of 1e5 a floor leaning by 8e-10 is 8e-5 mm off the turned section's stop a quarter turn from
/// its start, eight times the resolution, and the chamfer is refused. On the level floor, and on
/// one whose lean is 2e-7 mm there, it is cut.
#[test]
fn a_floor_that_leans_off_a_large_rims_axis_is_not_taken_for_one_about_it() {
    let r = 1e5;
    let [s, m] = section(0.2, 1.0, 1.0, false);
    let takes = TAU * (r * s - m);
    let ask = |lean: f64| {
        let body = boss_on_a_leaning_plate(r, lean);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{lean}: {report:.400?}");
        let e = edge_at(&body, [0.0, r, 0.2]);
        chamfered(
            &body,
            e,
            Chamfer::Equal(mm(1.0)),
            EdgeOverflow::RollPast,
            WallFoot::Stop,
        )
        .map(|o| {
            let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
            assert!(report.is_clean(), "{lean}: {report:.400?}");
            vol(&body) - vol(&o)
        })
    };
    for lean in [0.0, 2e-12] {
        let took = ask(lean).unwrap();
        println!("lean {lean}: took {took}, {takes}");
        // two volumes near 7e11, each to a part in 1e12, and a part of 2e5
        assert!((took - takes).abs() < 2.0, "{lean}: {took}, not {takes}");
    }
    let why = ask(8e-10).unwrap_err();
    println!("lean 8e-10: {why}");
    assert!(why.starts_with("refused"), "{why}");
}

/// `n` strips' sum over `0..w` from the rim of the depth `depth(u)` turned about the axis at
/// radius 5, `out` where the strips stand outside the rim.
fn turned(depth: impl Fn(f64) -> f64, w: f64, out: bool) -> f64 {
    // Simpson's rule on 20 000 pairs: exact on a straight piece to rounding, 1e-9 at a kink
    let n = 40_000_u32;
    let du = w / f64::from(n);
    let at = |i: u32| {
        let u = f64::from(i) * du;
        depth(u) * if out { 5.0 + u } else { 5.0 - u }
    };
    let inner: f64 = (1..n)
        .map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    TAU * (at(0) + inner + at(n)) * du / 3.0
}

/// A disc of radius 5, `h` high, with a post `w` smaller on it: on a plate, or free. And a hole of
/// that radius with a floor `h` down, in a recess `w` wider.
fn between_walls(h: f64, w: f64) -> [(&'static str, Brep, [f64; 3]); 3] {
    let up = [0.0, 0.0, 1.0];
    let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let disc = cylinder([0.0, 0.0, 10.0], up, 5.0, h);
    let post = cylinder([0.0, 0.0, 10.0 + 0.5 * h], up, 5.0 - w, 5.0);
    let recess = cut(&plate, &cylinder([0.0, 0.0, 8.0], up, 5.0 + w, 3.0));
    let bore = cylinder([0.0, 0.0, 8.0 - h], up, 5.0, 3.0);
    let rim = [0.0, 5.0, 10.0 + h];
    [
        ("disc", union(&union(&plate, &disc), &post), rim),
        ("free disc", union(&disc, &post), rim),
        ("bore", cut(&recess, &bore), [0.0, 5.0, 8.0]),
    ]
}

/// The volume taken: the body is clean and one solid under Full.
fn sound(body: &Brep, o: &Brep) -> f64 {
    let report = with_cx(|cx| scx_check::check(o, cx, Scope::Full).unwrap());
    let clean = report.is_clean() && report.class == Class::Solid;
    assert!(clean, "{:?} {:?}", report.list, report.undecided);
    vol(body) - vol(o)
}

/// Row `PF8362`: both faces beside the rim are shorter than the chamfer, a wall at the far side of
/// each. It stops on both, what is left of its chord between them. Before, it stopped at the one
/// the trace names and cut in under the other's wall: 12.2145 for 10.0699 at 0.6. Where the floors
/// leave nothing of the chord it is refused with a size that fits, as the pin refuses them all.
#[test]
fn a_chamfer_past_both_faces_of_a_rim_stops_at_both_walls() {
    let mut wrong = Vec::new();
    for (h, w, a, b) in [
        (0.6, 0.6, 1.0, 1.0),
        (0.6, 0.3, 1.0, 0.8),
        (0.3, 0.6, 0.8, 1.0),
        (0.2, 0.2, 1.0, 1.0),
        (0.5, 0.5, 1.0, 1.0),
    ] {
        for (what, body, rim) in between_walls(h, w) {
            let e = edge_at(&body, rim);
            let size = Chamfer::Distances {
                first: mm(a),
                second: mm(b),
                along: flat_beside(&body, e),
            };
            let case = format!("{what} {h} by {w}, {a} by {b}");
            let takes = turned(|u| h.min(b * (1.0 - u / a)), w, what == "bore");
            // past the corner of the two floors, or through it
            let gone = w / a + h / b <= 1.0 + 1e-9;
            let got = chamfer(&body, e, size, EdgeOverflow::RollPast, WallFoot::Stop)
                .map(|o| sound(&body, &o));
            let right = match &got {
                Ok(took) => (took - takes).abs() < 1e-7,
                Err(InsertError::TooLarge { fits, .. }) => {
                    gone && what != "free disc" && *fits > 0.0 && *fits < h.min(w)
                }
                Err(_) => false,
            };
            if !right {
                wrong.push(format!("{case}: {got:?}, not {takes}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF8362`: a round of 1 on the free disc's rim, its ball tangent to the top, and to the
/// side or through the far rim where that is kept: the post on the disc stands whole. The pin
/// builds the same (0.8432686, 4.4731067, 5.8032005); before, the round cut in under the post.
#[test]
fn a_round_past_both_faces_of_a_free_disc_leaves_its_post_whole() {
    for (h, over) in [
        (0.2, EdgeOverflow::KeepEdges),
        (0.6, EdgeOverflow::KeepEdges),
        (0.6, EdgeOverflow::RollPast),
    ] {
        let [_, (_, body, rim), _] = between_walls(h, h);
        let ask = BlendAsk {
            edges: vec![edge_at(&body, rim)],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let options = BlendOptions {
            edge_overflow: over,
            wall_foot: WallFoot::Stop,
            ..BlendOptions::default()
        };
        let o = with_cx(|cx| blend_with(&body, &[ask], &options, cx).unwrap())
            .done
            .body;
        let foot = if over == EdgeOverflow::KeepEdges {
            (1.0 - (1.0 - h) * (1.0 - h)).sqrt()
        } else {
            1.0
        };
        let depth = |u: f64| h.min(1.0 - (1.0 - (foot - u) * (foot - u)).max(0.0).sqrt());
        let (took, takes) = (sound(&body, &o), turned(depth, h, false));
        assert!(
            (took - takes).abs() < 1e-6,
            "{h} {over:?}: {took}, not {takes}"
        );
    }
}

/// Row `PF8362`: a post inside the chamfer's band on the disc's top but not about its axis is no
/// floor of the section. A small pin keeps its column; a wide post is refused, never undercut.
#[test]
fn a_chamfer_past_a_low_disc_s_side_does_not_cut_under_a_post_off_its_axis() {
    let up = [0.0, 0.0, 1.0];
    let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let disc = union(&plate, &cylinder([0.0, 0.0, 10.0], up, 5.0, 0.2));
    let made = |x: f64, r: f64| {
        let body = union(&disc, &cylinder([x, 0.0, 9.0], up, r, 5.0));
        let e = edge_at(&body, [0.0, 5.0, 10.2]);
        let size = Chamfer::Equal(mm(1.0));
        let made = chamfer(&body, e, size, EdgeOverflow::RollPast, WallFoot::Stop);
        (body, made)
    };
    let whole = turned(|u| (1.0 - u).min(0.2), 1.0, false);
    let (body, pinned) = made(4.5, 0.2);
    let (took, takes) = (sound(&body, &pinned.unwrap()), whole - PI * 0.04 * 0.2);
    assert!((took - takes).abs() < 1e-7, "{took}, not {takes}");
    // the wide one by its foot
    let (body, wide) = made(0.3, 4.5);
    let Err(InsertError::IntoMaterial { across, .. }) = wide else {
        panic!("{:?}", wide.map(|o| vol(&body) - vol(&o)));
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(foot),
        ..
    } = body.edge(across).unwrap().shape()
    else {
        panic!("{across:?}");
    };
    assert!((foot.radius().mm() - 4.5).abs() < 1e-9);
}
