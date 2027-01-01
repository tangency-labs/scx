// Written for solidcorex. Apache-2.0.
//! Row PF13441 (#4156): a pyramid's ridge rounded below a disc round it, the joints rounded before.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan, cos, hypot, sin};
use scx_num::vector3d::Point3;
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper, extrude};

use crate::sc::{block, cut, cylinder, edge_at, frame, mm, polygon, union, vol};

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// How far a wall stands from the axis at height `z`.
fn wall(z: f64) -> f64 {
    24.0 * cos(PI / 5.0) * (1.0 - z / 36.0)
}

/// The five-sided pyramid, its corners on a circle of 24 at 0 and its tip at 36, cut off at 35.
fn bare() -> Brep {
    let pts: Vec<[f64; 2]> = (0..5)
        .map(|i| TAU / 5.0 * f64::from(i))
        .map(|a| [24.0 * cos(a), 24.0 * sin(a)])
        .collect();
    under(Proofs::Prove, |cx| {
        let region = Region::new(polygon(&pts), vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        extrude(
            &region,
            &f,
            Span::new(mm(0.0), mm(35.0)),
            Taper::new(atan(wall(0.0) / 36.0), Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    })
}

/// The pyramid with a disc of radius `disc` round it from 10 to 14.
fn pyramid(disc: f64) -> Brep {
    union(
        &bare(),
        &cylinder([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], disc, 4.0),
    )
}

/// Every edge between the pyramid and the disc, whose axis stands `off` the pyramid's along y: those a wall's
/// plane and the disc's side or one of its ends hold.
fn joints_with(b: &Brep, disc: f64, off: f64) -> Vec<EdgeId> {
    let joint = |p: Point3| {
        let walled = (0..5).any(|i| {
            let a = TAU / 5.0 * (f64::from(i) + 0.5);
            (p.x * cos(a) + p.y * sin(a) - wall(p.z)).abs() < 1e-6
        });
        let far = hypot(p.x, p.y - off);
        let ended = (p.z - 10.0).abs().min((p.z - 14.0).abs()) < 1e-6 && far < disc + 1e-6;
        let beside = (far - disc).abs() < 1e-6 && p.z > 10.0 - 1e-6 && p.z < 14.0 + 1e-6;
        walled && (ended || beside)
    };
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7, 1.0]
                .iter()
                .all(|s| joint(curve.point(interval.min() + s * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn joints(b: &Brep, disc: f64) -> Vec<EdgeId> {
    joints_with(b, disc, 0.0)
}

fn ridge(b: &Brep, i: usize, z: f64) -> EdgeId {
    let (a, q) = (TAU / 5.0 * i as f64, 24.0 * (1.0 - z / 36.0));
    edge_at(b, [q * cos(a), q * sin(a), z])
}

fn round(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    under(proofs, |cx| {
        blend(
            b,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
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

/// What rounds of `s` take off one ridge below the disc after the joints were rounded by `foot`: the
/// round's section square to the ridge, each slice as long as it is from the ground to the side edges.
///
/// The foot's ball touches a wall where its centre stands `foot` off it and `disc + foot` off the axis (`disc`
/// wide of the ridge's end: on its round side), or `foot` below the disc (its underside).
fn takes(disc: f64, foot: f64, s: f64) -> f64 {
    taken(disc, foot, s, true)
}

/// [`takes`] for a round of `s`, or a chamfer of `s` along both walls.
fn taken(disc: f64, foot: f64, s: f64, round: bool) -> f64 {
    let lean = atan(wall(0.0) / 36.0);
    let n = [
        cos(lean) * cos(PI / 5.0),
        cos(lean) * sin(PI / 5.0),
        sin(lean),
    ];
    let long = hypot(24.0, 36.0);
    // up the ridge, square to it into the wall, and square to it into the solid
    let up = [-24.0 / long, 0.0, 36.0 / long];
    let into = [n[1] * up[2], n[2] * up[0] - n[0] * up[2], -n[1] * up[0]].map(|x| -x);
    let into = if into[1] < 0.0 {
        into.map(|x| -x)
    } else {
        into
    };
    let half = acos(-up[2] * into[0] + up[0] * into[2]);
    let on = |t: f64, w: f64| [0, 1, 2].map(|i| [24.0, 0.0, 0.0][i] + t * up[i] + w * into[i]);
    let length = |w: f64| {
        let p = on(0.0, w);
        let end = if disc < 24.0 * (1.0 - 10.0 / 36.0) {
            let (x, y) = (p[0] + foot * n[0], p[1] + foot * n[1]);
            let (a, b) = (up[0] * up[0], x * up[0]);
            (-b - (b * b - a * (x * x + y * y - (disc + foot) * (disc + foot))).sqrt()) / a
        } else {
            (10.0 - foot - p[2] - foot * n[2]) / up[2]
        };
        end + p[2] / up[2]
    };
    let (centre, tan) = (s / sin(half), sin(half) / cos(half));
    let (near, far) = (centre - s, s * cos(half) * cos(half) / sin(half));
    let wide = |k: f64| {
        let arc = (s * s - (k - centre) * (k - centre)).max(0.0).sqrt();
        2.0 * (k * tan - if k > near { arc } else { 0.0 })
    };
    let slice = |k: f64| wide(k) * length(k / cos(half));
    // the arc starts as a root does: the second part is even in its own variable
    let steps = 2000_u32;
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let sum: f64 = (0..=steps)
            .map(|i| {
                let c = if i == 0 || i == steps {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                c * f(f64::from(i) / f64::from(steps))
            })
            .sum();
        sum / (3.0 * f64::from(steps))
    };
    if !round {
        let deep = s * cos(half);
        return simpson(&|x| 2.0 * deep * x * tan * length(s * x) * deep);
    }
    simpson(&|x| slice(near * x) * near)
        + simpson(&|x| slice(near + (far - near) * x * x) * 2.0 * x * (far - near))
}

/// The disc's seam turned by `turn`, its axis `off` the pyramid's along y.
fn pyramid_with(disc: f64, turn: f64, off: f64) -> Brep {
    let f = frame(
        [0.0, off, 10.0],
        [0.0, 0.0, 1.0],
        [cos(turn), sin(turn), 0.0],
    );
    let round = under(Proofs::Prove, |cx| {
        scx_make::cylinder(&f, mm(disc), mm(4.0), cx).unwrap().body
    });
    union(&bare(), &round)
}

fn jointed(disc: f64) -> Brep {
    let b = pyramid(disc);
    round(&b, joints(&b, disc), 0.5, Proofs::Prove).unwrap()
}

/// What is wrong with `edges` of `b` rounded by `s` in both modes: `want` is to be taken off (below zero: put
/// on), each round with its end a face more, and the full check clean.
fn wrong(name: &str, b: &Brep, edges: &[EdgeId], s: f64, want: f64) -> Vec<String> {
    let mut said = vec![];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut say = |what: String| said.push(format!("{name}, {s} {proofs:?}: {what}"));
        let m = match round(b, edges.to_vec(), s, proofs) {
            Ok(m) => m,
            Err(e) => {
                say(format!("{} {e}", e.name()));
                continue;
            }
        };
        let took = vol(b) - vol(&m);
        if (took - want).abs() >= 1e-8 {
            say(format!("took {took}, not {want}"));
        }
        let more = m.faces().count() - b.faces().count();
        if more != 2 * edges.len() {
            say(format!("{more} faces more"));
        }
        if !clean(&m, proofs) {
            say("not clean".into());
        }
    }
    said
}

fn holds(name: &str, b: &Brep, edges: &[EdgeId], s: f64, want: f64) {
    let said = wrong(name, b, edges, s, want);
    assert!(said.is_empty(), "{said:#?}");
}

/// One ridge below the disc, from discs it comes out through the side of (16 to 17.2) to those it ends under
/// (18.4 and wider).
#[test]
fn a_ridge_below_the_disc_ends_on_its_walls_side_edges() {
    let mut said = vec![];
    for (disc, sizes) in [
        (16.0, &[0.01, 0.3, 1.0, 4.0][..]),
        (16.9, &[0.3]),
        (17.0, &[0.05, 0.3, 1.0]),
        (17.1, &[0.3]),
        (17.2, &[0.05, 0.3, 1.2]),
        (18.4, &[0.3]),
        (20.0, &[0.3, 1.0]),
    ] {
        let b = jointed(disc);
        for &s in sizes {
            let want = takes(disc, 0.5, s);
            said.extend(wrong(&format!("{disc}"), &b, &[ridge(&b, 0, 5.0)], s, want));
        }
    }
    assert!(said.is_empty(), "{said:#?}");
}

/// The disc first in the union, the pyramid second.
#[test]
fn a_disc_the_pyramid_is_joined_to() {
    let disc = cylinder([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], 17.0, 4.0);
    let b = union(&disc, &bare());
    let b = round(&b, joints(&b, 17.0), 0.5, Proofs::Prove).unwrap();
    holds(
        "disc first",
        &b,
        &[ridge(&b, 0, 5.0)],
        0.3,
        takes(17.0, 0.5, 0.3),
    );
}

/// All five in one call, below before above and above before below.
#[test]
fn all_ridges_in_either_order() {
    let b = jointed(17.0);
    let at = |b: &Brep, z: f64| (0..5).map(|i| ridge(b, i, z)).collect::<Vec<_>>();
    // above the disc the walls' side edges are lines: the section times the length
    let above = 5.0 * 0.136_342_88;
    for s in [0.05, 0.3] {
        let (mut five, want) = (at(&b, 5.0), 5.0 * takes(17.0, 0.5, s));
        holds("five", &b, &five, s, want);
        five.reverse();
        holds("five from the last", &b, &five, s, want);
    }
    let up = round(&b, at(&b, 24.0), 0.3, Proofs::Prove).unwrap();
    assert!((vol(&b) - vol(&up) - above).abs() < 1e-8);
    holds(
        "after",
        &up,
        &at(&up, 5.0),
        0.3,
        5.0 * takes(17.0, 0.5, 0.3),
    );
    let low = round(&b, at(&b, 5.0), 0.3, Proofs::Prove).unwrap();
    holds("before", &low, &at(&low, 24.0), 0.3, above);
}

/// The disc's seam on the ridge and where the usual cylinders have it. (Across one of the short joints beside
/// the ridge the joints themselves are refused, before a ridge is asked.)
#[test]
fn wherever_the_discs_seam_lies() {
    let mut said = vec![];
    for turn in [0.0, 0.6131, PI / 5.0, 1.226, 1.9] {
        let b = pyramid_with(17.0, turn, 0.0);
        let b = match round(&b, joints(&b, 17.0), 0.5, Proofs::Prove) {
            Ok(b) => b,
            Err(e) => {
                said.push(format!("{turn}: the joints: {} {e}", e.name()));
                continue;
            }
        };
        for i in [0, 1] {
            let (e, name) = (ridge(&b, i, 5.0), format!("{turn} {i}"));
            said.extend(wrong(&name, &b, &[e], 0.3, takes(17.0, 0.5, 0.3)));
        }
    }
    assert!(said.is_empty(), "{said:#?}");
}

/// The same between spline copies of every face. The copies of the joints' rounds have a crease of their own at
/// 16 and 17 (a knot span of rounding's width), so the check is asked to find no more than before.
#[test]
fn on_spline_copies() {
    let faults = |b: &Brep, proofs: Proofs| {
        under(proofs, |cx| {
            let found = scx_check::check(b, cx, Scope::Full).unwrap();
            (found.list.len(), found.undecided.len())
        })
    };
    let mut said = vec![];
    for disc in [16.0, 17.1, 20.0] {
        let b = scx_bodyq::nurbs_twin(&jointed(disc), &[]).unwrap().body;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let m = match round(&b, vec![ridge(&b, 0, 5.0)], 0.3, proofs) {
                Ok(m) => m,
                Err(e) => {
                    said.push(format!("{disc} {proofs:?}: {} {e}", e.name()));
                    continue;
                }
            };
            let (took, want) = (vol(&b) - vol(&m), takes(disc, 0.5, 0.3));
            let (after, before) = (faults(&m, proofs), faults(&b, proofs));
            if (took - want).abs() >= 1e-8 || after != before {
                said.push(format!(
                    "{disc} {proofs:?}: took {took}, not {want}; {after:?} {before:?}"
                ));
            }
        }
    }
    assert!(said.is_empty(), "{said:#?}");
}

/// The same shape hollow: a block less the pyramid and its disc, the round put on where it was taken off.
#[test]
fn in_a_hollow_of_that_shape() {
    for disc in [17.0, 20.0] {
        let b = cut(
            &block([-40.0, -40.0, 0.0], [80.0, 80.0, 50.0]),
            &pyramid(disc),
        );
        let b = round(&b, joints(&b, disc), 0.5, Proofs::Prove).unwrap();
        let e = ridge(&b, 0, 5.0);
        holds(&format!("{disc}"), &b, &[e], 0.3, -takes(disc, 0.5, 0.3));
    }
}

/// Side edges that are not alike: a disc off the pyramid's axis, or joints of two radii. No surface swept from
/// one holds the other, and the round is refused. A disc off by less than the accuracy is as one that is not.
/// So is a round too wide for the short curved joints, whose rails would end past them.
#[test]
fn side_edges_not_alike_or_too_short_are_refused() {
    let refused = |name: &str, b: &Brep, s: f64| {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = round(b, vec![ridge(b, 0, 5.0)], s, proofs);
            assert!(made.is_err(), "{name} {proofs:?}");
        }
    };
    let off = |by: f64| {
        let b = pyramid_with(17.0, PI / 5.0, by);
        round(&b, joints_with(&b, 17.0, by), 0.5, Proofs::Prove).unwrap()
    };
    for by in [0.001, 0.000_01] {
        refused(&format!("off by {by}"), &off(by), 0.3);
    }
    let b = off(0.000_002);
    holds(
        "off by 2e-6",
        &b,
        &[ridge(&b, 0, 5.0)],
        0.3,
        takes(17.0, 0.5, 0.3),
    );

    let b = pyramid(17.0);
    let (one, two): (Vec<_>, Vec<_>) = joints(&b, 17.0).into_iter().partition(|&e| {
        let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
            return false;
        };
        let p = curve.point(interval.mid());
        p.y > 0.0 && p.x > 9.0
    });
    for r in [0.4, 0.499_99] {
        let asks = [(one.clone(), r), (two.clone(), 0.5)].map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        let b = under(Proofs::Prove, |cx| blend(&b, &asks, cx).unwrap().done.body);
        refused(&format!("joints of {r} and 0.5"), &b, 0.3);
    }
    refused("too wide", &jointed(17.2), 2.0);
}

/// A short grant ends in a spent budget or in the same body, and a stopped call is stopped. A crossing with
/// a face's seam may ask up to half of what is left for a proof the body does not need, so the work
/// stated goes with the grant, and a part of it can do.
#[test]
fn a_short_grant_below_the_disc_is_a_spent_budget() {
    let b = jointed(17.0);
    for b in [scx_bodyq::nurbs_twin(&b, &[]).unwrap().body, b] {
        let run = |limit: u64, stopped: bool| {
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
            if stopped {
                stop.set();
            }
            let settings = Settings::new().with_budget(limit);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: vec![ridge(&b, 0, 5.0)],
                size: Size::Radius(mm(0.3)),
                section: Section::Circle,
            };
            let made = blend(&b, &[ask], &mut cx);
            made.map(|m| (vol(&m.done.body), m.done.report.work))
        };
        let (made, used) = run(u64::MAX, false).unwrap();
        let (mut built, mut spent) = (0, 0);
        for limit in (1..=16).map(|k| used * k / 16).chain([used - 1]) {
            match run(limit, false) {
                Ok((volume, _)) => {
                    assert_eq!(volume, made, "{limit} of {used}");
                    built += 1;
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                    spent += 1;
                }
            }
        }
        assert!(built > 0 && spent > 0, "{built} {spent}");
        let stopped = run(u64::MAX, true).unwrap_err();
        assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{stopped:?}");
    }
}

/// A chamfer below the disc ends where a round does. A run-on over the rounds there is not built, so asking for
/// one changes nothing, and says so; the rule before refuses it, as it did.
#[test]
fn a_chamfer_below_the_disc_ends_where_a_round_does() {
    use scx_blend::{BlendOptions, Chamfer, EndStyle, blend_with};
    use scx_brep::op::WarningKind;
    for disc in [16.0, 17.0, 17.2] {
        let b = jointed(disc);
        for ends in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("{disc} {ends:?} {proofs:?}");
                let ask = BlendAsk {
                    edges: vec![ridge(&b, 0, 5.0)],
                    size: Size::Chamfer(Chamfer::Equal(mm(0.3))),
                    section: Section::Chord,
                };
                let opts = BlendOptions {
                    ends,
                    ..BlendOptions::default()
                };
                let made = under(proofs, |cx| blend_with(&b, &[ask], &opts, cx));
                if ends == EndStyle::AsBefore {
                    assert!(made.is_err(), "{name}");
                    continue;
                }
                let m = made.unwrap_or_else(|e| panic!("{name}: {e}")).done;
                let (took, want) = (vol(&b) - vol(&m.body), taken(disc, 0.5, 0.3, false));
                assert!((took - want).abs() < 1e-8, "{name}: {took} {want}");
                assert!(clean(&m.body, proofs), "{name}");
                let nothing =
                    |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::RunOnChangedNothing);
                let said = m.report.warnings.iter().any(nothing);
                assert_eq!(said, ends == EndStyle::RunOn, "{name}");
            }
        }
    }
}
