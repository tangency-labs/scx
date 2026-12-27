// Written for solidcorex. Apache-2.0.
//! A groove whose hollow floor turns up into a flat ramp, across a disc: the floor's arc on the disc's
//! wall goes exactly smoothly into the ramp's edge on the same wall, and only the face under the two
//! changes there (row PF9234, review 1318V). The arc picked alone stops square at that joint, by
//! Brett's D166; the ramp's edge is a pick of its own, or the tangent chain's.

#![allow(clippy::unwrap_used, clippy::panic)] // test

use scx_blend::{BlendAsk, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::Segment;

use crate::sc::{chain, cut, edge_at, extrude_in, extrude_xy, frame, mm, p2, union, vol};

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> scx_blend::BlendOptions {
    scx_blend::BlendOptions {
        ends: scx_blend::EndStyle::Square,
        ..scx_blend::BlendOptions::default()
    }
}

/// The ramp's angle, in degrees, where a test does not name its own.
const RAMP: f64 = 60.0;

/// The disc of radius 18 with a tip at (6, 25), z -10 to 10, cleared above z 0 in front of y 0 and, behind it,
/// over a floor of radius 5 and the ramp of `ramp` degrees it runs into; half a disc 10 high stands on the cleared half.
fn part(ramp: f64) -> Brep {
    let (s, c) = fmath::sin_cos(ramp.to_radians());
    // where the tip's line touches the disc
    let at = fmath::atan2(25.0, 6.0) - fmath::acos(18.0 / 661.0_f64.sqrt());
    let (qs, qc) = fmath::sin_cos(at);
    let q = [18.0 * qc, 18.0 * qs];
    let disc = vec![
        Segment::line(p2(q[0], q[1]), p2(6.0, 25.0)),
        Segment::line(p2(6.0, 25.0), p2(-18.0, 0.0)),
        Segment::arc(p2(0.0, 0.0), p2(-18.0, 0.0), p2(q[0], q[1]), Sense::Forward),
    ];
    let base = extrude_xy(disc, Vec::new(), -10.0, 10.0);
    let low = [5.0 * s, 5.0 * (1.0 - c)];
    let top = p2(low[0] + (15.0 - low[1]) * c / s, 15.0);
    let low = p2(low[0], low[1]);
    let groove = vec![
        Segment::line(low, top),
        Segment::line(top, p2(-30.0, 15.0)),
        Segment::line(p2(-30.0, 15.0), p2(-30.0, 0.0)),
        Segment::line(p2(-30.0, 0.0), p2(0.0, 0.0)),
        Segment::arc(p2(0.0, 5.0), p2(0.0, 0.0), low, Sense::Forward),
    ];
    let along = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let groove = extrude_in(&along, groove, Vec::new(), 0.0, 80.0);
    let half = vec![
        Segment::line(p2(18.0, 0.0), p2(-18.0, 0.0)),
        Segment::arc(p2(0.0, 0.0), p2(-18.0, 0.0), p2(18.0, 0.0), Sense::Forward),
    ];
    union(
        &cut(&base, &groove),
        &extrude_xy(half, Vec::new(), 0.0, 10.0),
    )
}

/// The floor's arc, and its ramp's edge, on the disc's wall.
fn picks(b: &Brep) -> [EdgeId; 2] {
    let on = |y: f64, z: f64| [(324.0 - y * y).sqrt(), y, z];
    let (s, c) = fmath::sin_cos((RAMP / 2.0).to_radians());
    let arc = edge_at(b, on(5.0 * s, 5.0 * (1.0 - c)));
    let (s, c) = fmath::sin_cos(RAMP.to_radians());
    let up = edge_at(b, on(5.0 * s + 3.0 * c, 5.0 * (1.0 - c) + 3.0 * s));
    [arc, up]
}

/// The volume of `b` with `ask` under `proofs`, on a body with 11 faces and nothing for the Full check to
/// find.
fn left(b: &Brep, ask: BlendAsk, proofs: Proofs) -> f64 {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let what = format!("{ask:?}, {proofs:?}");
    let got = blend_with(b, &[ask], &stopping(), &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.undecided.is_empty(),
        "{what}: {report:?}"
    );
    assert_eq!(got.faces().count(), 11, "{what}");
    vol(&got)
}

/// The arc's round stops square there too, clean at every size: where its end lay a few 1e-7 from a knot
/// of its own net, the sampled cut by the end's plane folded back and forth over its last 1e-5 (radius
/// 1.99 and 2). The volumes taken are sums of sections of the ball's path, its centre in closed form,
/// written without the kernel and good to 3e-4.
#[test]
fn a_round_of_the_floors_arc_stops_square_and_clean() {
    let b = part(RAMP);
    let [arc, _] = picks(&b);
    let whole = vol(&b);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, want) in [
            (1.0, Some(1.4813)),
            (1.5, Some(3.4538)),
            (1.99, None),
            (2.0, Some(6.3627)),
            (2.01, None),
            (2.5, Some(10.3013)),
        ] {
            let ask = BlendAsk {
                edges: vec![arc],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let took = whole - left(&b, ask, proofs);
            assert!(
                want.is_none_or(|w: f64| (took - w).abs() < 3e-4),
                "{r}, {proofs:?}: {took}"
            );
        }
    }
}

/// The arc's chamfer ends square at the joint, and that of both edges goes on up the ramp and out over
/// its top. The volumes are integrals written without the kernel: feet `d` along each face's section
/// in the planes square to the edge, a line between them, summed finely along the edge (row PF9766). Chamfers of 1 and more on both edges are
/// refused at the ramp's top, as before D166.
#[test]
fn a_chamfer_of_the_floors_arc_stops_square_where_the_ramp_begins() {
    let b = part(RAMP);
    let [arc, up] = picks(&b);
    let mut along = chain(&b, &[arc]);
    along.sort_unstable();
    let mut two = vec![arc, up];
    two.sort_unstable();
    assert_eq!(
        along, two,
        "the tangent chain takes the ramp's edge and stops at its top"
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (edges, d, want) in [
            (vec![arc], 0.5, 17_894.585_047),
            (vec![arc], 1.0, 17_892.485_740),
            (vec![arc], 2.0, 17_883.549_212),
            (vec![arc], 3.0, 17_867.527_736),
            (vec![arc, up], 0.5, 17_893.524_865),
        ] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let v = left(&b, ask, proofs);
            assert!(
                (v - want).abs() < 1e-5,
                "{edges:?}, {d}, {proofs:?}: {v} against {want}"
            );
        }
    }
}

/// The floor's arc alone on the tip's flat side beside a ramp of 30 degrees and on the disc's wall beside
/// one of 80, square at the joint: the same integrals as above. The widest was refused while it ran on.
#[test]
fn a_chamfer_of_the_arc_stops_square_beside_other_ramps() {
    for (ramp, flat, d, want) in [(30.0, true, 1.5, 3.581_005), (80.0, false, 2.5, 25.193_115)] {
        let (b, arc) = beside(ramp, flat);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let took = vol(&b) - left(&b, equal(arc, d), proofs);
            assert!(
                (took - want).abs() < 10.0 * 6.0 * 5e-6,
                "ramp {ramp}, flat {flat}, {d}, {proofs:?}: took {took}, want {want}"
            );
        }
    }
}

/// Four wide ones on the flat side are refused, square or not, and solidcore has no right body for them either. The square ends
/// would take 6.167679, 9.326622, 12.984191 and 20.968050: a kernel that builds one is held to
/// that here.
#[test]
fn four_wider_chamfers_of_the_arc_are_refused() {
    for (ramp, flat, d) in [
        (30.0, true, 2.0),
        (30.0, true, 2.5),
        (30.0, true, 3.0),
        (45.0, true, 3.0),
    ] {
        let (b, arc) = beside(ramp, flat);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend_with(&b, &[equal(arc, d)], &stopping(), &mut cx);
            let took = got.map(|g| vol(&b) - vol(&g.done.body));
            assert!(
                took.is_err(),
                "ramp {ramp}, flat {flat}, {d}, {proofs:?}: {took:?}"
            );
        }
    }
}

fn equal(arc: EdgeId, d: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![arc],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// [`part`] with a ramp of `ramp` degrees, and the floor's arc on the tip's line from (-18, 0) to (6, 25)
/// where `flat`, on the disc's wall otherwise.
fn beside(ramp: f64, flat: bool) -> (Brep, EdgeId) {
    let b = part(ramp);
    let (s, c) = fmath::sin_cos((ramp / 2.0).to_radians());
    let y = 5.0 * s;
    let x = if flat {
        -18.0 + 0.96 * y
    } else {
        (324.0 - y * y).sqrt()
    };
    let arc = edge_at(&b, [x, y, 5.0 * (1.0 - c)]);
    (b, arc)
}
