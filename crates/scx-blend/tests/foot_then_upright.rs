// Written for solidcorex. Apache-2.0.
//! Row PF12587 (#3264): the uprights of a leaning post rounded or chamfered after its foot was.
//! Truths: the section times the length between the side lines and the top for a round and for a
//! chamfer that stops, an integral over the height for a chamfer that runs on over the filled foot.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EndChoice, EndStyle, Size, blend, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan2, cos, hypot, sin, tan};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper, extrude};

use crate::sc::{arc, block, common, edge_at, extrude_in, frame, line, mm, polygon, union, vol};

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn post(n: usize, lean: f64) -> Brep {
    let w = TAU / n as f64;
    let pts: Vec<[f64; 2]> = (0..n)
        .map(|i| [15.0 * cos(w * i as f64), 15.0 * sin(w * i as f64)])
        .collect();
    let made = under(Proofs::Prove, |cx| {
        let region = Region::new(polygon(&pts), vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        extrude(
            &region,
            &f,
            Span::new(mm(0.0), mm(15.0)),
            Taper::new(lean.to_radians(), Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    });
    union(&block([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]), &made)
}

fn feet(b: &Brep, n: usize) -> Vec<EdgeId> {
    let ap = 15.0 * cos(PI / n as f64);
    (0..n)
        .map(|i| {
            let a = TAU / n as f64 * (i as f64 + 0.5);
            edge_at(b, [ap * cos(a), ap * sin(a), 10.0])
        })
        .collect()
}

fn upright(b: &Brep, n: usize, lean: f64, i: usize) -> EdgeId {
    let half = PI / n as f64;
    let q = (15.0 * cos(half) - 8.0 * tan(lean.to_radians())) / cos(half);
    let a = TAU / n as f64 * i as f64;
    edge_at(b, [q * cos(a), q * sin(a), 18.0])
}

fn go(
    b: &Brep,
    edges: Vec<EdgeId>,
    round: bool,
    r: f64,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(r)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    };
    under(proofs, |cx| {
        blend(
            b,
            &[BlendAsk {
                edges,
                size,
                section,
            }],
            cx,
        )
        .map(|d| d.done.body)
    })
}

fn clean(b: &Brep, proofs: Proofs) -> bool {
    under(proofs, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap().is_clean()
    })
}

/// The angle between two walls' outward normals.
fn turn(n: usize, lean: f64) -> f64 {
    let a = lean.to_radians();
    acos(cos(a) * cos(a) * cos(TAU / n as f64) + sin(a) * sin(a))
}

/// A level step along the axis as a length along the upright.
fn slant(n: usize, lean: f64) -> f64 {
    let t = tan(lean.to_radians()) / cos(PI / n as f64);
    (1.0 + t * t).sqrt()
}

/// What a round of `s` takes off one upright from the foot's side lines to the top: its section,
/// the same all along, times that length.
fn round_takes(n: usize, lean: f64, foot: f64, s: f64) -> f64 {
    let phi = turn(n, lean);
    let from = foot * (1.0 - sin(lean.to_radians()));
    s * s * (tan(phi / 2.0) - phi / 2.0) * (15.0 - from) * slant(n, lean)
}

/// What a chamfer of `s` takes: its plane run on to the plate, integrated over the height. The level
/// section is the corner of the post, filled foot included, past that plane.
fn chamfer_takes(n: usize, lean: f64, foot: f64, s: f64) -> f64 {
    let (a, half) = (lean.to_radians(), PI / n as f64);
    let deep = s * sin(turn(n, lean) / 2.0) * slant(n, lean);
    let wide = 1.0 / tan(half);
    let centre = foot / cos(a) - foot * tan(a);
    // the height is `foot (1 - cos u)`: the integrand is smooth in `u`
    let at = |u: f64| {
        let flare = centre - foot * sin(u) + foot * (1.0 - cos(u)) * tan(a);
        let d = flare / cos(half) + deep;
        d * d * wide * foot * sin(u)
    };
    let (to, steps) = (PI / 2.0 - a, 2000_u32);
    let step = to / f64::from(steps);
    let inner: f64 = (1..steps)
        .map(|i| at(f64::from(i) * step) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (at(0.0) + at(to) + inner) * step / 3.0 + deep * deep * wide * (15.0 - foot * (1.0 - sin(a)))
}

/// A post of `n` walls with its foot rounded by `foot`.
fn footed(n: usize, lean: f64, foot: f64) -> Brep {
    let b = post(n, lean);
    go(&b, feet(&b, n), true, foot, Proofs::Prove).unwrap()
}

fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// One to all uprights of a leaning post after its foot's round: each round ends on the plane of its
/// two walls' side lines, from the least lean to 45 degrees, in and out.
#[test]
fn rounds_end_on_the_side_lines_of_the_foot() {
    for (n, lean, s, ups) in [
        (5, 0.001, 0.3, 1),
        (5, 0.05, 0.3, 1),
        (5, 5.0, 0.3, 5),
        (5, 5.0, 2.0, 1),
        (5, 28.0, 0.3, 1),
        (5, -0.001, 0.3, 1),
        (5, -5.0, 1.0, 2),
        (4, 5.0, 0.3, 4),
        (4, -45.0, 0.3, 1),
        (3, 5.0, 0.3, 1),
        (8, 5.0, 0.3, 1),
    ] {
        let b = footed(n, lean, 0.5);
        let want = round_takes(n, lean, 0.5, s) * ups as f64;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let picks = (0..ups).map(|i| upright(&b, n, lean, i)).collect();
            let m = go(&b, picks, true, s, proofs)
                .unwrap_or_else(|e| panic!("{n} at {lean}, {s} {proofs:?}: {e}"));
            let took = vol(&b) - vol(&m);
            assert!(
                (took - want).abs() < 1e-8,
                "{n} at {lean}, {s}: {took} {want}"
            );
            // each round and its cap
            assert_eq!(m.faces().count(), b.faces().count() + 2 * ups);
            assert!(clean(&m, proofs), "{n} at {lean}, {s} {proofs:?}");
        }
    }
}

/// A chamfer crosses the foot's rounds and runs on down to the plate, narrow ones too.
#[test]
fn chamfers_run_on_over_the_foot() {
    for (n, lean, s) in [
        (5, 0.001, 0.3),
        (5, 0.05, 0.3),
        (5, 5.0, 1.0),
        (5, -0.001, 0.3),
        (5, -1.0, 0.3),
        (5, -5.0, 0.3),
        (4, -5.0, 0.3),
        (8, 5.0, 0.3),
    ] {
        let b = footed(n, lean, 0.5);
        let want = chamfer_takes(n, lean, 0.5, s);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let m = go(&b, vec![upright(&b, n, lean, 0)], false, s, proofs)
                .unwrap_or_else(|e| panic!("{n} at {lean}, {s} {proofs:?}: {e}"));
            let took = vol(&b) - vol(&m);
            assert!(
                (took - want).abs() < 1e-8,
                "{n} at {lean}, {s}: {took} {want}"
            );
            assert!(clean(&m, proofs), "{n} at {lean}, {s} {proofs:?}");
        }
    }
}

/// The same ends between the walls' spline copies.
#[test]
fn rounds_end_there_on_spline_copies() {
    for (n, lean, ups) in [(5, 0.001, 1), (5, 5.0, 5), (4, -5.0, 4), (4, -45.0, 1)] {
        let b = nets(&footed(n, lean, 0.5));
        let want = round_takes(n, lean, 0.5, 0.3) * ups as f64;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let picks = (0..ups).map(|i| upright(&b, n, lean, i)).collect();
            let m = go(&b, picks, true, 0.3, proofs)
                .unwrap_or_else(|e| panic!("{n} at {lean} {proofs:?}: {e}"));
            let took = vol(&b) - vol(&m);
            assert!((took - want).abs() < 1e-8, "{n} at {lean}: {took} {want}");
            assert!(clean(&m, proofs), "{n} at {lean} {proofs:?}");
        }
    }
}

/// Every grant short of what the round, the chamfer that stops and the one that runs on take ends in a spent
/// budget, never in another answer, and a stopped call is stopped.
#[test]
fn a_short_grant_is_a_spent_budget() {
    let b = footed(5, 5.0, 0.5);
    let chamfer = Size::Chamfer(Chamfer::Equal(mm(0.3)));
    for (size, section, ends) in [
        (Size::Radius(mm(0.3)), Section::Circle, EndStyle::AsBefore),
        (chamfer.clone(), Section::Chord, EndStyle::Square),
        (chamfer, Section::Chord, EndStyle::RunOn),
    ] {
        for b in [nets(&b), b.clone()] {
            let opts = BlendOptions {
                ends,
                ..BlendOptions::default()
            };
            let run = |limit: u64, stopped: bool| {
                let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
                if stopped {
                    stop.set();
                }
                let settings = Settings::new().with_budget(limit);
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![upright(&b, 5, 5.0, 0)],
                    size: size.clone(),
                    section,
                };
                let made = blend_with(&b, &[ask], &opts, &mut cx);
                made.map(|m| (vol(&m.done.body), m.done.report.work))
            };
            let name = format!("{size:?} {ends:?}");
            let (made, used) = match run(u64::MAX, false) {
                Ok(made) => made,
                // a chamfer that runs on over spline copies is refused as before
                Err(e) => {
                    assert_eq!(ends, EndStyle::RunOn, "{name}: {e:?}");
                    continue;
                }
            };
            assert!(used > 1000, "{name}: {used}");
            // the last steps of a blend take what is left, so a grant just short of the work stated can do
            for limit in (1..=16).map(|k| used * k / 16).chain([used - 1]) {
                match run(limit, false) {
                    Ok((volume, _)) => {
                        assert_eq!(volume, made, "{name}: {limit} of {used}");
                        assert!(limit > used / 10 * 9, "{name}: {limit} of {used}");
                    }
                    Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}, {limit}: {e:?}"),
                }
            }
            let stopped = run(u64::MAX, true).unwrap_err();
            assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{name}: {stopped:?}");
        }
    }
}

/// A chamfer over the foot's rounds, by each style (Brett D209): `Square` ends it flat where the edge ends and
/// names what stays, `RunOn` goes on to the plate and says so, as `AsBefore` does. A round ends in one place by
/// all three; so does, flat, a chamfer on an upright post, whose foot has a corner's face between its rounds.
#[test]
fn a_chamfer_stops_or_runs_on_as_asked() {
    for (n, lean) in [
        (5, 0.0),
        (5, 0.001),
        (5, 5.0),
        (5, -5.0),
        (4, 0.0),
        (4, 5.0),
        (8, 5.0),
    ] {
        let b = footed(n, lean, 0.5);
        let foot = 0.5;
        let up = 15.0 - foot * (1.0 - sin(f64::to_radians(lean)));
        let flat = 0.3 * 0.3 * sin(turn(n, lean)) / 2.0 * up * slant(n, lean);
        let on = if lean == 0.0 {
            flat
        } else {
            chamfer_takes(n, lean, foot, 0.3)
        };
        let round = round_takes(n, lean, foot, 0.3);
        for (chord, wants) in [(true, [on, flat, on]), (false, [round; 3])] {
            let (size, section) = if chord {
                (Size::Chamfer(Chamfer::Equal(mm(0.3))), Section::Chord)
            } else {
                (Size::Radius(mm(0.3)), Section::Circle)
            };
            let edges = vec![upright(&b, n, lean, 0)];
            let asks = [BlendAsk {
                edges,
                size,
                section,
            }];
            let styles = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];
            for (style, want) in styles.into_iter().zip(wants) {
                let opts = BlendOptions {
                    ends: style,
                    ..BlendOptions::default()
                };
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let name = format!("{n} at {lean}, chord {chord}, {style:?} {proofs:?}");
                    let offered = under(proofs, |cx| blend_ends(&b, &asks, &opts, cx)).unwrap();
                    let offered = offered.iter().filter(|x| x.choice == EndChoice::Offered);
                    assert_eq!(offered.count(), usize::from(chord && lean != 0.0), "{name}");
                    let made = under(proofs, |cx| blend_with(&b, &asks, &opts, cx))
                        .unwrap_or_else(|e| panic!("{name}: {e}"));
                    let took = vol(&b) - vol(&made.done.body);
                    assert!((took - want).abs() < 1e-7, "{name}: {took} {want}");
                    assert!(clean(&made.done.body, proofs), "{name}");
                    let says = |f: fn(&WarningKind) -> bool| {
                        made.done
                            .report
                            .warnings
                            .iter()
                            .filter(|w| f(&w.kind))
                            .count()
                    };
                    let stopped = says(|k| matches!(k, WarningKind::BlendStoppedAtEnd { .. }));
                    let ran = says(|k| matches!(k, WarningKind::BlendRanPastEnd { .. }));
                    let is = |s| usize::from(chord && lean != 0.0 && style == s);
                    assert_eq!(
                        (stopped, ran),
                        (is(EndStyle::Square), is(EndStyle::RunOn)),
                        "{name}"
                    );
                }
            }
        }
    }
}

/// The common part of two drawings extruded across each other, a wall in each going over at height 5 into an arc
/// of radius `hypot(d, 3 + d)` that flares out to the plate. At `d = 0` the arcs go on tangent to the walls. Else
/// each turns off its wall by `atan(d / (3 + d))` and still bends away.
fn flared(d: f64, swapped: bool) -> Brep {
    let drawn = |h: f64| {
        let (c, r) = ([8.0 + d, 5.0 + d], hypot(d, 3.0 + d));
        let (from, to) = (atan2(-3.0 - d, -d), atan2(-d, -3.0 - d));
        vec![
            line([-10.0, h], [10.0, h]),
            line([10.0, h], [10.0, 2.0]),
            line([10.0, 2.0], [8.0, 2.0]),
            arc(c, r, from, to - from),
            line([5.0, 5.0], [5.0, 12.0 + h]),
            line([5.0, 12.0 + h], [-10.0, 12.0 + h]),
            line([-10.0, 12.0 + h], [-10.0, h]),
        ]
    };
    // the drawing's x along X and along Y, its y up
    let a = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let a = extrude_in(&a, drawn(0.0), vec![], 0.0, 40.0);
    let b = extrude_in(&b, drawn(0.1), vec![], 0.0, 40.0);
    if swapped {
        common(&b, &a)
    } else {
        common(&a, &b)
    }
}

/// A chamfer of 1 down the upright of [`flared`]. Where the arcs go on tangent it stops or runs on as asked, and
/// says which. Where they turn off the walls at an angle, however small a part of the plate the turn is, the end has
/// no choice: every style ends it at the joint, nothing says that it ran past or stopped short, and asking it to run
/// on is said to have changed nothing.
///
/// By hand: 7 of height over a triangle of area 1/2, and over the arcs `(2 (8 - sqrt(9 - u^2)) - 9)^2 / 2` for `u`
/// from 0 to 3, which is `(219 - 63 pi) / 2`.
#[test]
fn a_chamfer_beside_a_sharp_turn_ends_at_the_joint() {
    let flat = 3.5;
    for (d, on) in [
        (0.0, flat + (219.0 - 63.0 * PI) / 2.0),
        (1.0, flat),
        (2.0, flat),
        (6.0, flat),
    ] {
        for swapped in [false, true] {
            let b = flared(d, swapped);
            let e = edge_at(&b, [5.0, 5.0, 8.0]);
            let asks = [BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                section: Section::Chord,
            }];
            for (style, want) in [
                (EndStyle::AsBefore, on),
                (EndStyle::Square, flat),
                (EndStyle::RunOn, on),
            ] {
                let opts = BlendOptions {
                    ends: style,
                    ..BlendOptions::default()
                };
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let name = format!("{d}, swapped {swapped}, {style:?} {proofs:?}");
                    let offered = under(proofs, |cx| blend_ends(&b, &asks, &opts, cx)).unwrap();
                    let offered = offered.iter().filter(|x| x.choice == EndChoice::Offered);
                    assert_eq!(offered.count(), usize::from(d == 0.0), "{name}");
                    let made = under(proofs, |cx| blend_with(&b, &asks, &opts, cx))
                        .unwrap_or_else(|e| panic!("{name}: {e}"));
                    let took = vol(&b) - vol(&made.done.body);
                    assert!((took - want).abs() < 1e-7, "{name}: {took} {want}");
                    assert!(clean(&made.done.body, proofs), "{name}");
                    // the chamfer's lowest corners: at the joint, or on the plate
                    let low = made
                        .made
                        .iter()
                        .flat_map(|m| made.done.body.face(m.face()).unwrap().uses())
                        .map(|u| u.end().point().z)
                        .fold(f64::INFINITY, f64::min);
                    let foot = if want == flat { 5.0 } else { 2.0 };
                    assert!((low - foot).abs() < 1e-9, "{name}: {low}");
                    let said: Vec<&str> = made
                        .done
                        .report
                        .warnings
                        .iter()
                        .filter_map(|w| match w.kind {
                            WarningKind::BlendStoppedAtEnd { .. } => Some("stopped"),
                            WarningKind::BlendRanPastEnd { .. } => Some("ran"),
                            WarningKind::RunOnChangedNothing => Some("nothing"),
                            _ => None,
                        })
                        .collect();
                    let want: &[&str] = match (style, d == 0.0) {
                        (EndStyle::Square, true) => &["stopped"],
                        (EndStyle::RunOn, true) => &["ran"],
                        (EndStyle::RunOn, false) => &["nothing"],
                        _ => &[],
                    };
                    assert_eq!(said, want, "{name}");
                }
            }
        }
    }
}
