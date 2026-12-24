// Written for solidcorex. Apache-2.0.
//! Row `PF6951`: a blend stops on a wall standing on its face whatever form the faces have. A
//! slab's front edge blended by 1 with a wall 0.5 back from it, on the part as made and as its
//! NURBS twin (every face its NURBS image, read as the plane or cylinder it is). The band
//! reaches past the wall's foot: by default it stops on the wall carried down
//! ([`WallFoot::Stop`](scx_blend::WallFoot)), and cut under it a chamfer takes the whole of its
//! triangle.
//!
//! Closed forms, by the length: a chamfer's depth `y` in from the edge is `1 - y`, so it takes
//! `1/2`, of which `1/8` lies past 0.5; a round's is `1 - sqrt(1 - (1 - y)^2)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_planar::{Segment, nurbs_segments};
use scx_surface::blend::Section;

use crate::sc::{
    block, chamfer, chamfer_cut_under, cut, cylinder, edge_at, extrude_in, extrude_xy, frame, mm,
    p2, polygon, round, sound, union, vol,
};

type By = fn(&Brep, &[EdgeId], f64) -> Result<Brep, InsertError>;

/// `by` 1 on the edge at `at`, on `body` and on its net twin, takes `takes`.
fn each_form_takes(what: &str, body: &Brep, at: [f64; 3], by: By, takes: f64) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    for (form, b) in [("as made", body), ("net", &net)] {
        let what = format!("{what}, {form}");
        let out = by(b, &[edge_at(b, at)], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &out);
        let took = vol(b) - vol(&out);
        assert!((took - takes).abs() < 1e-7, "{what}: {took}, not {takes}");
    }
}

/// What a round of 1 takes over the first 0.5 from its edge, by the length.
fn round_to_the_wall() -> f64 {
    let circle = |t: f64| 0.5 * (t * (1.0 - t * t).sqrt() + scx_num::fmath::asin(t));
    0.5 - (circle(1.0) - circle(0.5))
}

/// `by` 1 on the edge at `at` of `body` as made takes `takes`; its net twin, whose curved wall the
/// route into the walls does not take, is refused by name, geometry promoted or not.
fn as_made_takes(what: &str, body: &Brep, at: [f64; 3], by: (By, bool), takes: f64) {
    let (by, round) = by;
    let out = by(body, &[edge_at(body, at)], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(what, &out);
    let took = vol(body) - vol(&out);
    assert!((took - takes).abs() < 1e-7, "{what}: {took}, not {takes}");
    for promote in [true, false] {
        as_nets_refused(what, body, at, round, promote);
    }
}

/// The blend of 1 at `at` on the net twin, under Prove and Sample, its planes read as planes
/// (`promote`) or not: the wall's foot is judged on the nets, and the blend that would run under
/// it is refused: into the material, or as a foot not decided under Prove, whose arm proves only
/// that a foot is clear.
fn as_nets_refused(what: &str, body: &Brep, at: [f64; 3], round: bool, promote: bool) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let ask = BlendAsk {
        edges: vec![edge_at(&net, at)],
        size: if round {
            Size::Radius(mm(1.0))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(1.0)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promote);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend(&net, std::slice::from_ref(&ask), &mut cx) {
            Ok(out) => panic!(
                "{what}, {proofs:?}: takes {}",
                vol(&net) - vol(&out.done.body)
            ),
            Err(e) => assert!(is_the_wall_s(&e), "{what}, {proofs:?}: {e:?}"),
        }
    }
}

const FRONT: [f64; 3] = [30.0, 0.0, 0.0];

fn slab() -> Brep {
    block([0.0, 0.0, -10.0], [60.0, 30.0, 10.0])
}

/// The wall runs along the whole edge: a step.
#[test]
fn a_step_s_front_edge_stops_on_the_riser() {
    let step = union(&slab(), &block([0.0, 0.5, 0.0], [60.0, 29.5, 10.0]));
    each_form_takes("chamfer", &step, FRONT, chamfer, 60.0 * 0.375);
    each_form_takes("cut under", &step, FRONT, chamfer_cut_under, 60.0 * 0.5);
    each_form_takes("round", &step, FRONT, round, 60.0 * round_to_the_wall());
    as_nets_refused("chamfer", &step, FRONT, false, false);
    as_nets_refused("round", &step, FRONT, true, false);
}

/// The wall is a block's, 20 long in the middle of the edge.
#[test]
fn a_block_standing_near_the_edge_keeps_what_is_under_it() {
    let body = union(&slab(), &block([20.0, 0.5, 0.0], [20.0, 20.0, 5.0]));
    each_form_takes("chamfer", &body, FRONT, chamfer, 30.0 - 20.0 * 0.125);
    let past = 1.0 - PI / 4.0 - round_to_the_wall();
    let takes = 60.0 * (1.0 - PI / 4.0) - 20.0 * past;
    each_form_takes("round", &body, FRONT, round, takes);
}

/// The slab with a wall on it over x in 20..40 whose front is the arc of a parabola with ends at
/// `y = ends` and its tangents meeting at `y = apex`: a net no form of which is a plane.
fn bowed(ends: f64, apex: f64) -> Brep {
    let front = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[20.0, ends], [30.0, apex], [40.0, ends]],
        None,
    )
    .unwrap();
    let outline = [
        nurbs_segments(&front).unwrap(),
        vec![
            Segment::line(p2(40.0, ends), p2(40.0, 20.0)),
            Segment::line(p2(40.0, 20.0), p2(20.0, 20.0)),
            Segment::line(p2(20.0, 20.0), p2(20.0, ends)),
        ],
    ]
    .concat();
    union(&slab(), &extrude_xy(outline, Vec::new(), 0.0, 5.0))
}

/// What of a round's section lies past a wall `1 - a` back from its edge: `1 - sqrt(1 - t^2)`
/// over `t` in 0..a.
fn round_past(a: f64) -> f64 {
    a - 0.5 * (a * (1.0 - a * a).sqrt() + scx_num::fmath::asin(a))
}

/// `f` over `from..to` by Simpson's rule on 400 steps.
fn simpson(f: impl Fn(f64) -> f64, from: f64, to: f64) -> f64 {
    let h = (to - from) / 400.0;
    let mut sum = f(from) + f(to);
    for i in 1..400 {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(from + f64::from(i) * h);
    }
    sum * h / 3.0
}

/// The wall bows towards the edge: `y = 0.5 + s^2 / 100` at `s` along from its middle. A chamfer
/// keeps `(0.5 - s^2 / 100)^2 / 2` past it for `s^2 < 50`, which integrates to
/// `2 / 15 sqrt(50)`; a round what [`round_past`] sums to over the same. The net twin took
/// the whole band before; it is refused.
#[test]
fn a_curved_net_wall_is_never_cut_under() {
    let body = bowed(1.5, -0.5);
    let near = 50.0_f64.sqrt();
    let takes = 30.0 - 2.0 / 15.0 * near;
    as_made_takes("chamfer", &body, FRONT, (chamfer, false), takes);
    let kept = 2.0 * simpson(|s| round_past(0.5 - s * s / 100.0), 0.0, near);
    let takes = 60.0 * (1.0 - PI / 4.0) - kept;
    as_made_takes("round", &body, FRONT, (round, true), takes);
}

/// The wall bows away from the edge: `y = 1.5 - s^2 / 100`, so it stands in the band only near
/// its ends, `s` from `sqrt(50)` to 10. A chamfer keeps `(s^2 / 100 - 0.5)^2 / 2` there, which
/// integrates to `7 / 6 - 2 / 15 sqrt(50)` over both.
#[test]
fn a_net_wall_bowed_away_is_not_cut_under_at_its_ends() {
    let body = bowed(0.5, 2.5);
    let near = 50.0_f64.sqrt();
    let takes = 30.0 - (7.0 / 6.0 - 2.0 / 15.0 * near);
    as_made_takes("chamfer", &body, FRONT, (chamfer, false), takes);
    let kept = 2.0 * simpson(|s| round_past(s * s / 100.0 - 0.5), near, 10.0);
    let takes = 60.0 * (1.0 - PI / 4.0) - kept;
    as_made_takes("round", &body, FRONT, (round, true), takes);
}

/// The wall is a cylinder: a disc of radius 20 with a boss of 19.5 on it, its rim's chamfer
/// `2 pi rho (rho - 19)` over `rho` in 19.5..20. Its net twin is refused.
#[test]
fn a_disc_s_rim_stops_on_the_boss() {
    let up = [0.0, 0.0, 1.0];
    let body = union(
        &cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0),
        &cylinder([0.0; 3], up, 19.5, 5.0),
    );
    let at = |x: f64| x * x * x / 3.0 - 19.0 * x * x / 2.0;
    let takes = 2.0 * PI * (at(20.0) - at(19.5));
    as_made_takes("chamfer", &body, [-20.0, 0.0, 0.0], (chamfer, false), takes);
}

/// What `ask` takes of `body` under `proofs`, or the refusal.
fn takes(body: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<f64, InsertError> {
    takes_with(body, ask, (proofs, true))
}

/// [`takes`], geometry promoted or not.
fn takes_with(
    body: &Brep,
    ask: BlendAsk,
    (proofs, promote): (Proofs, bool),
) -> Result<f64, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, &[ask], &mut cx)?.done.body;
    sound("blended", &out);
    Ok(vol(body) - vol(&out))
}

fn is_the_wall_s(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::IntoMaterial { .. }
            | InsertError::TooLarge { .. }
            | InsertError::Unrolled {
                why: RollWhy::WallFoot { .. },
                ..
            }
    )
}

/// `ask` of the edge at `at` on `body` and its net twin is refused for the wall. By Prove, which
/// does not show the foot clear, as too large, naming the size `fits` whose contact reaches the
/// foot, less the fit margin of 0.01; by Sample, whose stations find the foot in the band, as
/// into the material, or as too large by the same size.
fn is_refused_for_the_wall(
    what: &str,
    body: &Brep,
    (at, fits): ([f64; 3], f64),
    ask: impl Fn(&Brep, EdgeId) -> BlendAsk,
) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    for (form, b) in [("as made", body), ("net", &net)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = takes(b, ask(b, edge_at(b, at)), proofs);
            let named = match (&got, proofs) {
                (Err(InsertError::TooLarge { fits: named, .. }), _) => {
                    (named - (fits - 0.01)).abs() < 1e-5
                }
                (Err(InsertError::IntoMaterial { .. }), Proofs::Sample) => true,
                _ => false,
            };
            assert!(named, "{what}, {form}, {proofs:?}: {got:?}");
        }
    }
}

/// `z` in `0..5` over the parabola's arc with ends at `(0, ends)`, `(60, ends)` and its tangents
/// meeting at `y = apex`, back to `y = 30`.
fn long_step(ends: f64, apex: f64) -> Brep {
    let foot = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, ends], [30.0, apex], [60.0, ends]],
        None,
    )
    .unwrap();
    let outline = [
        nurbs_segments(&foot).unwrap(),
        vec![
            Segment::line(p2(60.0, ends), p2(60.0, 30.0)),
            Segment::line(p2(60.0, 30.0), p2(0.0, 30.0)),
            Segment::line(p2(0.0, 30.0), p2(0.0, ends)),
        ],
    ]
    .concat();
    extrude_xy(outline, Vec::new(), 0.0, 5.0)
}

/// A sharp edge's band is wider than its size says: on a wedge of 30 degrees a round of 1 sets
/// back `cot(15 deg)` = 3.732 on the top, and a step's foot at `y = 3.375 + s^2 / 7200` (`s` from
/// the middle, 3.5 at the ends) lies in it over the whole length, more than 3 from the edge.
/// The wedge's edge runs either way along x.
#[test]
fn a_wall_in_a_sharp_edge_s_wide_band_is_judged() {
    let low = 30.0 * scx_num::fmath::tan(PI / 6.0);
    for x in [1.0, -1.0] {
        let f = frame([0.0; 3], [x, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // the frame's y is z times the sense of x
        let mut corners = [[0.0, 0.0], [30.0, -x * low], [30.0, 0.0]];
        if x < 0.0 {
            corners.reverse();
        }
        let (z0, z1) = if x > 0.0 { (0.0, 60.0) } else { (-60.0, 0.0) };
        let wedge = extrude_in(&f, polygon(&corners), Vec::new(), z0, z1);
        let body = union(&wedge, &long_step(3.5, 3.25));
        let ask = |_: &Brep, e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let fits = 3.375 * scx_num::fmath::tan(PI / 12.0);
        is_refused_for_the_wall(&format!("wedge along {x}"), &body, (FRONT, fits), ask);
    }
}

/// A chamfer 1 down the front and 4 back on the top, by its distance and angle on the front: its
/// other setback is four times the one it names. The step's foot at `y = 3.7 + s^2 / 4500`, in
/// the band, stands before the cut's far side.
#[test]
fn a_wall_in_a_distance_angle_chamfer_s_far_band_is_judged() {
    let body = union(&slab(), &long_step(3.9, 3.5));
    let ask = |b: &Brep, e| {
        let front = b
            .edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| {
                let on = b.face(f).unwrap();
                let mut ends = on.uses().flat_map(|u| u.edge().ends());
                ends.all(|v| b.vertex(v).unwrap().point().y.abs() < 1e-9)
            })
            .unwrap();
        BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(1.0),
                angle: scx_num::fmath::atan(4.0),
                along: front,
            }),
            section: Section::Chord,
        }
    };
    is_refused_for_the_wall("distance and angle", &body, (FRONT, 3.7 / 4.0), ask);
}

/// A tongue 0.75 wide and 30 long whose top runs on into a wider pad past the picked edge's end:
/// a round boss on the pad, 2 past that end and 1.5 back, whole or half, stands beside no part
/// of the band. The tongue's edge is blended as it is without the boss.
#[test]
fn a_boss_past_the_end_of_the_edge_is_no_wall_of_the_band() {
    let pad = block([30.0, -5.0, -10.0], [10.0, 25.0, 10.0]);
    let plain = union(&block([0.0, 0.0, -10.0], [30.0, 0.75, 10.0]), &pad);
    let boss = cylinder([32.0, 1.5, 0.0], [0.0, 0.0, 1.0], 0.25, 3.0);
    let half = cut(&boss, &block([31.0, 0.0, -1.0], [1.0, 4.0, 6.0]));
    // the ball rests on the tongue's far edge, its centre `sqrt(15) / 4` under it
    let under = PI / 4.0 - (0.25 - round_past(0.25));
    let round = 30.0 * (0.75 * 15.0_f64.sqrt() / 4.0 - under);
    for (what, body) in [
        ("plain", plain.clone()),
        ("boss", union(&plain, &boss)),
        ("half a boss", union(&plain, &half)),
    ] {
        let e = edge_at(&body, [15.0, 0.0, 0.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (size, section, truth) in [
                (
                    Size::Chamfer(Chamfer::Equal(mm(1.0))),
                    Section::Chord,
                    14.0625,
                ),
                (Size::Radius(mm(1.0)), Section::Circle, round),
            ] {
                let ask = BlendAsk {
                    edges: vec![e],
                    size,
                    section,
                };
                let took = takes(&body, ask, proofs)
                    .unwrap_or_else(|e| panic!("{what}, {proofs:?}, {section:?}: {e:?}"));
                assert!(
                    (took - truth).abs() < 1e-7,
                    "{what}, {proofs:?}, {section:?}: {took}, not {truth}"
                );
            }
        }
    }
}

/// The net twin of the tongue with the boss builds as the twin
/// without it does, geometry promoted or not, under Prove and Sample.
#[test]
fn a_boss_elsewhere_costs_the_net_twin_no_blend() {
    let pad = block([30.0, -5.0, -10.0], [10.0, 25.0, 10.0]);
    let plain = union(&block([0.0, 0.0, -10.0], [30.0, 0.75, 10.0]), &pad);
    let with = union(
        &plain,
        &cylinder([32.0, 1.5, 0.0], [0.0, 0.0, 1.0], 0.25, 3.0),
    );
    let [plain, with] = [plain, with].map(|b| scx_bodyq::nurbs_twin(&b, &[]).unwrap().body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for promote in [true, false] {
            for (size, section) in [
                (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
                (Size::Radius(mm(1.0)), Section::Circle),
            ] {
                let took = |b: &Brep| {
                    let ask = BlendAsk {
                        edges: vec![edge_at(b, [15.0, 0.0, 0.0])],
                        size: size.clone(),
                        section,
                    };
                    takes_with(b, ask, (proofs, promote))
                };
                let what = format!("{proofs:?}, promote {promote}, {section:?}");
                match (took(&plain), took(&with)) {
                    (Ok(a), Ok(b)) => assert!((a - b).abs() < 1e-7, "{what}: {a}, {b}"),
                    (Ok(a), Err(e)) => panic!("{what}: {a} without the boss, {e:?} with it"),
                    (Err(_), _) => {}
                }
            }
        }
    }
}
