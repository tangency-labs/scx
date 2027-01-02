// Written for solidcorex. Apache-2.0.
//! A bar's rim blended under a boss that holds the bar's axis and hangs over the blend (row
//! `PF9317`): the space under the overhang is filled down to the blend (row `PF9334`), or the blend is
//! refused by name. It is never left open, which the body's volume shows. And the features of the bar's
//! end under a blend that reaches over them, near the wall (row `PF9445`) and under a chamfer as wide
//! as the bar (row `PF9444`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CreaseError, InsertError, KeepError, Size, WallFoot,
    blend_with,
};
use scx_boolean::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, mm, union, vol};

/// The integral of `f` over `[a, b]`, smooth but for square roots at its ends. The rule's own error is
/// under 1e-7 here: it goes with the square of the step.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000_u32;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            f(0.5 * (a + b) - 0.5 * (b - a) * fmath::cos(t)) * fmath::sin(t)
        })
        .sum::<f64>()
        * 0.5
        * (b - a)
        * step
}

/// The bar of radius 12 and height 24 with its boss `foot` wide at `off`, 3 high, its rim blended
/// by `r`: its volume with the overhang filled, and the space under the overhang.
fn truth(off: f64, foot: f64, r: f64, bevel: bool) -> (f64, f64) {
    let contact = 12.0 - r;
    let down = |rho: f64| {
        let t = rho - contact;
        if bevel {
            t
        } else {
            r - (r * r - t * t).max(0.0).sqrt()
        }
    };
    let taken = integral(contact, 12.0, |rho| 2.0 * PI * rho * down(rho));
    let part = |rho: f64| {
        let c = (rho * rho + off * off - foot * foot) / (2.0 * rho * off);
        2.0 * fmath::acos(c.clamp(-1.0, 1.0)) * rho * down(rho)
    };
    let near = foot - off;
    let gap = if contact < near {
        integral(contact, near, |rho| 2.0 * PI * rho * down(rho)) + integral(near, foot + off, part)
    } else {
        integral(contact, foot + off, part)
    };
    (PI * (144.0 * 24.0 + 3.0 * foot * foot) - taken + gap, gap)
}

fn blended(
    b: &Brep,
    edge: EdgeId,
    (r, bevel): (f64, bool),
    under: WallFoot,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: if bevel {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        } else {
            Size::Radius(mm(r))
        },
        section: if bevel {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let options = BlendOptions {
        wall_foot: under,
        ..BlendOptions::default()
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &options, cx).map(|d| d.done.body)
}

/// No gap under the boss, at any place round the axis, on planes and on nets: it is filled at every
/// angle (row `PF9334`, on nets issue 3841). On nets a blend may be refused, once by the trim's name, but
/// not for the gap.
#[test]
fn a_boss_over_a_rims_blend_never_hangs_over_a_gap() {
    let mut wrong = Vec::new();
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    for (off, foot, sizes) in [
        (0.5, 1.0, [10.9, 11.4]),
        (0.5, 3.0, [9.0, 9.4]),
        (0.5, 7.0, [4.6, 5.4]),
        (2.0, 7.0, [5.0, 6.5]),
        (0.5, 10.0, [1.6, 2.4]),
    ] {
        for angle in [0.0, 1.6, 3.1, PI] {
            let at = [off * fmath::cos(angle), off * fmath::sin(angle), 21.0];
            let made = union(&bar, &cylinder(at, [0.0, 0.0, 1.0], foot, 6.0));
            let net = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
            for (r, bevel) in sizes.iter().flat_map(|r| [(*r, false), (*r, true)]) {
                let (want, gap) = truth(off, foot, r, bevel);
                assert!(gap > 1e-5, "{foot} at {off}, {r}: no overhang");
                for (kind, b, proofs) in [
                    ("planes", &made, Proofs::Prove),
                    ("planes", &made, Proofs::Sample),
                    ("nets", &net, Proofs::Sample),
                ] {
                    let within = if kind == "nets" { 1e-3 } else { 1e-6 };
                    let what =
                        format!("{kind} {foot} at {off} {angle}, {r}, bevel {bevel}, {proofs:?}");
                    let edge = edge_at(b, [-12.0, 0.0, 24.0]);
                    match blended(b, edge, (r, bevel), WallFoot::Stop, proofs) {
                        Ok(o) => {
                            let short = want - vol(&o);
                            println!("built {what}: short by {short:e}, the gap {gap}");
                            if short.abs() > within {
                                wrong.push(format!("{what}: short by {short}, the gap {gap}"));
                            }
                        }
                        Err(InsertError::Kept {
                            cause: KeepError::GapUnder { .. },
                            ..
                        }) => {
                            wrong.push(format!("{what}: refused"));
                        }
                        // a net whose foot the round only just reaches is refused naming a size
                        Err(InsertError::TooLarge { .. }) if kind == "nets" => {
                            println!("refused as too large {what}");
                        }
                        // this one's trim does not finish, before the gap is looked for, since the
                        // curve's hits are searched for by leaves (PF8448): row PF10185
                        Err(InsertError::Crease {
                            cause:
                                CreaseError::Boolean(BooleanError::Unsupported(
                                    BooleanUnsupported::Nurbs {
                                        site: NurbsSite::AfterFoot(BooleanDefect::LooseSpan { .. }),
                                        ..
                                    },
                                )),
                            ..
                        }) if kind == "nets"
                            && !bevel
                            && (off, foot, r, angle) == (0.5, 1.0, 11.4, 3.1) =>
                        {
                            println!("not finished {what}");
                        }
                        Err(e) => wrong.push(format!("{what}: refused otherwise: {e:.200}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Asked to cut under the foot ([`WallFoot::CutUnder`]), a chamfer still does.
#[test]
fn a_chamfer_asked_to_cut_under_the_boss_still_does() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let made = union(
        &bar,
        &cylinder([-2.0, 0.0, 21.0], [0.0, 0.0, 1.0], 7.0, 6.0),
    );
    let (want, gap) = truth(2.0, 7.0, 5.5, true);
    let edge = edge_at(&made, [-12.0, 0.0, 24.0]);
    let o = blended(&made, edge, (5.5, true), WallFoot::CutUnder, Proofs::Prove).unwrap();
    let got = vol(&o);
    assert!(
        (got - (want - gap)).abs() < 1e-6,
        "{got}, not {}",
        want - gap
    );
}

/// How rims are asked: the first alone, each in an ask of its own, all in one.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Asked {
    First,
    Apart,
    Together,
}

/// The bar with its boss of 7 at -2, the bar's own vertex `seam` degrees round from +x, and a second bar of
/// radius 12 and height `high` at x = 40: every face a net, with the two bars' upper rims.
fn two_bars_of_nets(seam: f64, high: f64) -> (Brep, [EdgeId; 2]) {
    let bar = |x: f64, h: f64, seam: f64| {
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let x_dir = Vec3::new(c, s, 0.0);
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, x_dir).unwrap();
        let doc = Document::default();
        let made = scx_make::cylinder(&frame, mm(12.0), mm(h), &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    let boss = cylinder([-2.0, 0.0, 21.0], [0.0, 0.0, 1.0], 7.0, 6.0);
    let made = union(&union(&bar(0.0, 24.0, seam), &boss), &bar(40.0, high, 0.0));
    let net = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
    let rims = [[-12.0, 0.0, 24.0], [28.0, 0.0, high]].map(|p| edge_at(&net, p));
    (net, rims)
}

/// The blend by `(r, bevel)` of `rims` as `asked`, to end on the boss or cut under it.
fn both_blended(
    (body, rims): (&Brep, [EdgeId; 2]),
    asked: Asked,
    (r, bevel): (f64, bool),
    wall_foot: WallFoot,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = |edges: &[EdgeId]| BlendAsk {
        edges: edges.to_vec(),
        size: if bevel {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        } else {
            Size::Radius(mm(r))
        },
        section: if bevel {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let [first, second] = rims;
    let asks = match asked {
        Asked::First => vec![ask(&[first])],
        Asked::Apart => vec![ask(&[first]), ask(&[second])],
        Asked::Together => vec![ask(&rims)],
    };
    let options = BlendOptions {
        wall_foot,
        ..BlendOptions::default()
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &asks, &options, cx)?.done.body;
    let report = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    Ok(done)
}

/// The volume of [`two_bars_of_nets`] as [`both_blended`] should give it.
fn two_bars_blended(high: f64, asked: Asked, (r, bevel): (f64, bool), foot: WallFoot) -> f64 {
    let (filled, gap) = truth(2.0, 7.0, r, bevel);
    let taken = if asked == Asked::First {
        0.0
    } else {
        // what the first bar's rim loses with nothing standing over it
        PI * (144.0 * 24.0 + 147.0) - (filled - gap)
    };
    let first = if foot == WallFoot::Stop {
        filled
    } else {
        filled - gap
    };
    first + PI * 144.0 * high - taken
}

/// Asks for every one of `sizes` at every one of `seams`, and that each is built to its volume.
fn built_at_every_seam(
    high: f64,
    seams: &[f64],
    asked: &[(Asked, Proofs)],
    sizes: &[(f64, bool)],
    foot: WallFoot,
) {
    let mut wrong = Vec::new();
    for &seam in seams {
        let (body, rims) = two_bars_of_nets(seam, high);
        for &size in sizes {
            for &(asked, proofs) in asked {
                let want = two_bars_blended(high, asked, size, foot);
                let what = format!("{size:?} at {seam}, {asked:?}, {proofs:?}");
                match both_blended((&body, rims), asked, size, foot, proofs) {
                    Ok(o) if (vol(&o) - want).abs() < 1e-6 => {}
                    Ok(o) => wrong.push(format!("{what}: {}, not {want}", vol(&o))),
                    Err(e) => wrong.push(format!("{what}: {e:.200}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Issue 3841: on nets the bar's rim is chamfered under the boss wherever the bar's seam lies, half
/// round from it under the boss (0) or beside it, alone and with a second bar's rim in the same call.
#[test]
fn a_rim_on_nets_is_chamfered_under_a_boss_wherever_its_seam_lies() {
    // (the two figures of the issue, by the integral)
    for (asked, want) in [(Asked::First, 21387.697035), (Asked::Apart, 20576.118933)] {
        let got = two_bars_blended(24.0, asked, (5.0, true), WallFoot::Stop);
        assert!((got - want).abs() < 1e-6, "{got}, not {want}");
    }
    let asked = [
        (Asked::First, Proofs::Prove),
        (Asked::Apart, Proofs::Prove),
        (Asked::Together, Proofs::Sample),
    ];
    let seams = [0.0, 90.0, 180.0, 215.0];
    built_at_every_seam(24.0, &seams, &asked, &[(5.0, true)], WallFoot::Stop);
    let asked = [
        (Asked::First, Proofs::Sample),
        (Asked::Apart, Proofs::Sample),
    ];
    let sizes = [(4.0, true), (2.0, true)];
    built_at_every_seam(24.0, &[0.0, 90.0], &asked, &sizes, WallFoot::Stop);
}

/// Issue 3841: and rounded, which reads the second rim's cut from its circle and its wall's net.
#[test]
fn a_rim_on_nets_is_rounded_under_a_boss_wherever_its_seam_lies() {
    let asked = [
        (Asked::First, Proofs::Sample),
        (Asked::Apart, Proofs::Prove),
        (Asked::Together, Proofs::Sample),
    ];
    let seams = [0.0, 90.0, 180.0];
    built_at_every_seam(24.0, &seams, &asked, &[(5.0, false)], WallFoot::Stop);
    // cut under the boss, as a round asked to is
    let asked = [
        (Asked::First, Proofs::Prove),
        (Asked::Apart, Proofs::Sample),
    ];
    built_at_every_seam(24.0, &seams, &asked, &[(5.0, false)], WallFoot::CutUnder);
}

/// Issue 3841: the second bar 6 higher, so that it stands beside the boss: its rim's cut keeps to the
/// bar's own side of the circle, and leaves the room over the first bar's end alone.
#[test]
fn a_higher_bar_s_rim_is_blended_beside_a_boss_over_the_first_s() {
    let asked = [
        (Asked::Apart, Proofs::Prove),
        (Asked::Together, Proofs::Sample),
    ];
    let sizes = [(5.0, true), (5.0, false)];
    built_at_every_seam(30.0, &[0.0, 90.0], &asked, &sizes, WallFoot::Stop);
}

/// A chamfer asked to cut under the boss on nets does, beside a second bar's, where it did before
/// issue 3841: its trace still starts under the boss.
#[test]
fn a_chamfer_on_nets_asked_to_cut_under_the_boss_still_does() {
    let foot = WallFoot::CutUnder;
    for seam in [0.0, 90.0] {
        let first = [(Asked::First, Proofs::Prove)];
        built_at_every_seam(24.0, &[seam], &first, &[(5.0, true)], foot);
    }
    let apart = [
        (Asked::Apart, Proofs::Prove),
        (Asked::Apart, Proofs::Sample),
    ];
    built_at_every_seam(24.0, &[0.0], &apart, &[(5.0, true)], foot);
}

/// Whether `r` is the refusal of a gap the blend would leave.
fn gap_refused(r: &Result<Brep, InsertError>) -> bool {
    matches!(
        r,
        Err(InsertError::Kept {
            cause: KeepError::GapUnder { .. },
            ..
        })
    )
}

/// A body with an underside on the flat's plane before the blend is not refused for it: an arm that
/// runs out past the rim, and a boss an earlier chamfer was asked to cut under.
#[test]
fn an_underside_that_was_there_before_the_blend_is_no_gap_of_its_own() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let armed = union(&bar, &block([0.0, -2.0, 24.0], [20.0, 4.0, 3.0]));
    let gapped = {
        let made = union(
            &bar,
            &cylinder([-2.0, 0.0, 21.0], [0.0, 0.0, 1.0], 7.0, 6.0),
        );
        let edge = edge_at(&made, [12.0, 0.0, 24.0]);
        blended(&made, edge, (5.5, true), WallFoot::CutUnder, Proofs::Prove).unwrap()
    };
    // the round of the arc the arm leaves, which ends on the arm's walls
    let taken = integral(10.0, 12.0, |rho| {
        let t = rho - 10.0;
        let turn = 2.0 * PI - 2.0 * fmath::asin(2.0 / rho);
        turn * rho * (2.0 - (4.0 - t * t).max(0.0).sqrt())
    });
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = blended(
            &armed,
            edge_at(&armed, [-12.0, 0.0, 24.0]),
            (2.0, false),
            WallFoot::Stop,
            proofs,
        );
        println!(
            "arm {proofs:?}: {:?}, not {}",
            got.as_ref().map(vol),
            vol(&armed) - taken
        );
        assert!((vol(&got.unwrap()) - (vol(&armed) - taken)).abs() < 1e-6);
        // where the flat meets the first chamfer, clear of the boss
        for bevel in [false, true] {
            let got = blended(
                &gapped,
                edge_at(&gapped, [6.5, 0.0, 24.0]),
                (0.2, bevel),
                WallFoot::Stop,
                proofs,
            );
            println!(
                "gapped {proofs:?} bevel {bevel}: {:?}",
                got.as_ref().map(vol)
            );
            assert!(!gap_refused(&got));
        }
    }
}

/// An underside that was there before hides no new gap: the same boss with a sealed hollow below it, its
/// roof on the flat's plane, clear of the chamfer.
#[test]
fn a_hollow_under_the_boss_hides_no_gap() {
    let hollow = block([-6.0, -1.0, 22.0], [2.0, 2.0, 2.0]);
    let bar = cut(&cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0), &hollow);
    let made = union(
        &bar,
        &cylinder([-2.0, 0.0, 24.0], [0.0, 0.0, 1.0], 7.0, 3.0),
    );
    let edge = edge_at(&made, [-12.0, 0.0, 24.0]);
    let (filled, gap) = truth(2.0, 7.0, 5.0, true);
    assert!((vol(&made) - (PI * (144.0 * 24.0 + 147.0) - 8.0)).abs() < 1e-6);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = blended(&made, edge, (5.0, true), WallFoot::Stop, proofs);
        println!("hollow {proofs:?}: {:?}, gap {gap}", got.as_ref().map(vol));
        assert!(gap_refused(&got) || (vol(&got.unwrap()) - (filled - 8.0)).abs() < 1e-6);
    }
}

/// `picks` of `b` chamfered in one call, each by its own size.
fn chamfered(b: &Brep, picks: &[(EdgeId, f64)], promoted: bool) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|&(e, d)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        })
        .collect();
    let settings = Settings::new().with_geometry_promotion_disabled(!promoted);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), cx).map(|d| d.done.body)
}

/// `b`, and `b` with every face a net, which is asked with geometry promotion on and off.
fn on_nets_too(b: &Brep) -> [(&'static str, Brep, bool); 3] {
    let net = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    [
        ("planes", b.clone(), true),
        ("nets", net.clone(), true),
        ("nets, not promoted", net, false),
    ]
}

/// What a chamfer of `d` takes of the bar's rim.
fn bevel_of_bar(d: f64) -> f64 {
    integral(12.0 - d, 12.0, |rho| 2.0 * PI * rho * (rho - 12.0 + d))
}

/// A chamfer elsewhere in the same call that makes a flat facing down on the plane of the bar's end is
/// no gap under a boss of the bar, which has none: the low ridge of a prism beside it, and of an arm
/// of the same solid, on that plane and a hundredth above it.
#[test]
fn a_flat_another_chamfer_makes_on_the_plane_is_no_gap() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let d = 2.0_f64.sqrt();
    let mut wrong = Vec::new();
    // what the chamfer takes of the bar by itself: on nets it is fitted, a little off the cone
    let alone = on_nets_too(&bar).map(|(on, b, promoted)| {
        let rim = edge_at(&b, [-12.0, 0.0, 24.0]);
        let taken = vol(&bar) - vol(&chamfered(&b, &[(rim, d)], promoted).unwrap());
        let off = (taken - bevel_of_bar(d)).abs();
        assert!(
            off < if on == "planes" { 1e-6 } else { 1e-3 },
            "{on}: {off}"
        );
        taken
    });
    for up in [0.0, 0.01] {
        let f = crate::sc::frame([40.0, 5.0, up], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let ridge = crate::sc::polygon(&[[-3.0, 26.0], [0.0, 23.0], [3.0, 26.0]]);
        let prism = crate::sc::extrude_in(&f, ridge, Vec::new(), 0.0, 10.0);
        let apart = union(&bar, &prism);
        let arm = union(
            &block([37.0, -5.0, 26.0 + up], [17.0, 10.0, 4.0]),
            &block([50.0, -5.0, -4.0], [4.0, 10.0, 34.0 + up]),
        );
        let foot = union(&bar, &block([-12.0, -12.0, -4.0], [66.0, 24.0, 4.0]));
        let one = union(&union(&foot, &arm), &prism);
        for (kind, b) in [("apart", &apart), ("one solid", &one)] {
            let solid = vol(b);
            for ((on, b, promoted), taken) in on_nets_too(b).into_iter().zip(alone) {
                let want = solid - taken - 10.0;
                let picks = [
                    (edge_at(&b, [-12.0, 0.0, 24.0]), d),
                    (edge_at(&b, [40.0, 0.0, 23.0 + up]), d),
                ];
                for picks in [picks, [picks[1], picks[0]]] {
                    match chamfered(&b, &picks, promoted) {
                        Ok(o) if (vol(&o) - want).abs() < 1e-6 => {}
                        Ok(o) => wrong.push(format!("{kind} {on} {up}: {}, not {want}", vol(&o))),
                        Err(e) => wrong.push(format!("{kind} {on} {up}: {e:.200}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// An underside elsewhere on the plane that the same call makes smaller hides no gap: a block beside the
/// bar, its lower side on the plane of the bar's end, loses 100 of it to a chamfer, more than the
/// boss's overhang.
#[test]
fn an_underside_that_shrinks_elsewhere_hides_no_gap() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let boss = cylinder([-2.0, 0.0, 21.0], [0.0, 0.0, 1.0], 7.0, 6.0);
    let made = union(
        &union(&bar, &boss),
        &block([40.0, -10.0, 24.0], [20.0, 20.0, 10.0]),
    );
    let (filled, gap) = truth(2.0, 7.0, 5.0, true);
    let want = filled + 4000.0 - 250.0;
    for (on, b, promoted) in on_nets_too(&made) {
        let rim = edge_at(&b, [12.0, 0.0, 24.0]);
        let picks = [(rim, 5.0), (edge_at(&b, [40.0, 0.0, 24.0]), 5.0)];
        for picks in [picks, [picks[1], picks[0]]] {
            named_or_filled(&chamfered(&b, &picks, promoted), &b, rim, (want, gap), on);
        }
    }
}

/// Of two picked rims on one plane the one under the boss is named, whichever is asked first.
#[test]
fn the_rim_with_the_gap_is_named_of_two_on_one_plane() {
    let bar = |x: f64| cylinder([x, 0.0, 0.0], [0.0, 0.0, 1.0], 12.0, 24.0);
    let boss = cylinder([-2.0, 0.0, 21.0], [0.0, 0.0, 1.0], 7.0, 6.0);
    let made = union(&union(&bar(0.0), &boss), &bar(40.0));
    let (filled, gap) = truth(2.0, 7.0, 5.0, true);
    let want = filled + PI * 144.0 * 24.0 - bevel_of_bar(5.0);
    for (on, b, promoted) in on_nets_too(&made) {
        let rim = edge_at(&b, [12.0, 0.0, 24.0]);
        let picks = [(rim, 5.0), (edge_at(&b, [52.0, 0.0, 24.0]), 5.0)];
        for picks in [picks, [picks[1], picks[0]]] {
            named_or_filled(&chamfered(&b, &picks, promoted), &b, rim, (want, gap), on);
        }
    }
}

/// An underside left wholly off the bar beside its rim, a few resolutions wide, is no gap: an arm standing
/// on the bar's end reaches a hair past the rim, and its low lip is chamfered with the rim. Both
/// chamfers clear each other: the body is what the lip's takes of the arm and the rim's of the bar,
/// but for the arc the arm stands over.
#[test]
fn a_hair_of_an_arm_left_off_the_bar_is_no_gap() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let mut wrong = Vec::new();
    for past in [0.000_08, 0.000_32] {
        for half in [0.02, 0.04, 0.1, 0.4] {
            let x = 12.0 + past + 0.01;
            let arm = block([0.0, -half, 24.0], [x, 2.0 * half, 3.0]);
            let b = union(&bar, &arm);
            for size in [0.1, 2.0] {
                let rim_takes = integral(12.0 - size, 12.0, |rho| {
                    let open = 2.0 * PI - 2.0 * fmath::asin(half / rho);
                    rho * (rho - 12.0 + size) * open
                });
                let want = vol(&b) - half * 1e-4 - rim_takes;
                if (past, half) == (0.000_08, 0.02) {
                    let known = if size < 1.0 {
                        10_858.409_674
                    } else {
                        10_716.446_552
                    };
                    assert!((want - known).abs() < 1e-5, "{want}");
                }
                let picks = [
                    (edge_at(&b, [-12.0, 0.0, 24.0]), size),
                    (edge_at(&b, [x, 0.0, 24.0]), 0.01),
                ];
                for (order, picks) in [picks, [picks[1], picks[0]]].iter().enumerate() {
                    match chamfered(&b, picks, true) {
                        Ok(o) if (vol(&o) - want).abs() < 1e-5 => {}
                        Ok(o) => wrong.push(format!(
                            "{past}, {half}, {size}, {order}: {}, not {want}",
                            vol(&o)
                        )),
                        Err(e) => wrong.push(format!("{past}, {half}, {size}, {order}: {e:.200}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The refusal of the gap at `rim`, with the end it is on and the wall of the boss over it, or the body
/// with the overhang filled, of the volume `want`.
fn named_or_filled(
    got: &Result<Brep, InsertError>,
    b: &Brep,
    rim: EdgeId,
    (want, gap): (f64, f64),
    what: &str,
) {
    match got {
        Ok(o) => assert!(
            (vol(o) - want).abs() < 1e-6,
            "{what}: short by {}, the gap {gap}",
            want - vol(o)
        ),
        Err(InsertError::Kept {
            cause:
                KeepError::GapUnder {
                    support,
                    edge,
                    over,
                },
            ..
        }) => {
            assert_eq!(*edge, rim, "{what}");
            let end = |f: scx_brep::FaceId| b.face(f).unwrap().uses().any(|u| u.edge().id() == rim);
            assert!(end(*support), "{what}");
            // the boss's wall stands on the end and reaches its top
            let wall = b.face(over.unwrap()).unwrap();
            assert!(!end(wall.id()), "{what}");
            let top = wall.uses().filter_map(|u| u.edge().bounding_box());
            let top = top.map(|x| x.max().z).fold(0.0, f64::max);
            assert!((top - 27.0).abs() < 1e-4, "{what}: {top}");
        }
        // a net is not cut as a plane is there, and the size is refused before anything is built
        Err(e) if what == "nets, not promoted" => {
            assert!(e.to_string().contains("too large"), "{what}: {e:.300}");
        }
        Err(e) => panic!("{what}: {e:.300}"),
    }
}

/// What stands on the bar's end or is sunk in it: a boss or a hole 3 high or deep, or a bore through.
#[derive(Debug, Clone, Copy)]
enum On {
    Boss,
    Hole,
    Bore,
}

/// The bar with `on`, `wide` in radius and `off` the axis at `angle`.
fn bar_with(on: On, wide: f64, off: f64, angle: f64) -> Brep {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let (x, y) = (off * fmath::cos(angle), off * fmath::sin(angle));
    let pin = |z: f64, h: f64| cylinder([x, y, z], [0.0, 0.0, 1.0], wide, h);
    match on {
        On::Boss => union(&bar, &pin(21.0, 6.0)),
        On::Hole => cut(&bar, &pin(21.0, 6.0)),
        On::Bore => cut(&bar, &pin(-3.0, 30.0)),
    }
}

/// The volume of [`bar_with`] under a blend of its rim by `r`: the blended bar, and over the feature's
/// disc what it adds to the blended top or takes from it.
fn with_feature(on: On, wide: f64, off: f64, r: f64, bevel: bool) -> f64 {
    let contact = 12.0 - r;
    let top = |rho: f64| {
        let t = (rho - contact).max(0.0);
        24.0 - if bevel {
            t
        } else {
            r - (r * r - t * t).max(0.0).sqrt()
        }
    };
    let turn = |rho: f64| {
        if rho <= wide - off {
            return 2.0 * PI;
        }
        let c = (rho * rho + off * off - wide * wide) / (2.0 * rho * off);
        2.0 * fmath::acos(c.clamp(-1.0, 1.0))
    };
    let own = |rho: f64| {
        let h = top(rho);
        turn(rho)
            * rho
            * match on {
                On::Boss => 27.0 - h,
                On::Hole => -(h - 21.0).max(0.0),
                On::Bore => -h,
            }
    };
    let whole = |rho: f64| 2.0 * PI * rho * top(rho);
    let mut at = vec![(wide - off).abs(), wide + off];
    at.extend((wide > off).then_some(0.0));
    // the contact circle, and where a chamfer meets a hole's floor
    let kinks = [contact, contact + 3.0];
    at.extend(
        kinks
            .iter()
            .filter(|x| **x > (off - wide).max(0.0) && **x < off + wide),
    );
    at.sort_by(f64::total_cmp);
    let pieces = at.iter().zip(at.iter().skip(1)).filter(|(a, b)| a < b);
    integral(0.0, contact, whole)
        + integral(contact, 12.0, whole)
        + pieces.map(|(a, b)| integral(*a, *b, own)).sum::<f64>()
}

/// Wrong or refused blends of the bar's rim by `r` with each of `features` (radius, off the axis), on
/// planes in both modes and, `nets` asked, on nets.
fn faults(features: &[(On, f64, f64)], sizes: &[(f64, bool)], nets: bool) -> Vec<String> {
    let mut wrong = Vec::new();
    for &(on, wide, off) in features {
        for angle in [0.0, 0.3, 0.8, 2.4] {
            let made = bar_with(on, wide, off, angle);
            let net = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
            let mut bodies = vec![
                ("planes", &made, Proofs::Prove, 1e-6),
                ("planes", &made, Proofs::Sample, 1e-6),
            ];
            bodies.extend(nets.then_some(("nets", &net, Proofs::Sample, 1e-3)));
            for &(r, bevel) in sizes {
                let want = with_feature(on, wide, off, r, bevel);
                for (kind, b, proofs, within) in &bodies {
                    let what = format!("{kind} {on:?} {wide} at {off} {angle}, {r}, {bevel}");
                    let edge = edge_at(b, [-12.0, 0.0, 24.0]);
                    match blended(b, edge, (r, bevel), WallFoot::Stop, *proofs) {
                        Ok(o) if (vol(&o) - want).abs() <= *within => {}
                        Ok(o) => wrong.push(format!("{what} {proofs:?}: {}, not {want}", vol(&o))),
                        Err(e) => wrong.push(format!("{what} {proofs:?}: {e:.200}")),
                    }
                }
            }
        }
    }
    wrong
}

/// A hole whole in the band, near the wall, builds at every angle (row `PF9445`): whether the bar's
/// wall is in its way is no matter of how the bar is turned.
#[test]
fn a_hole_near_the_wall_is_blended_over_at_every_angle() {
    let features = [
        (On::Hole, 1.2, 10.4),
        (On::Hole, 1.2, 10.75),
        (On::Bore, 1.2, 10.4),
    ];
    let wrong = faults(&features, &[(3.0, false), (3.0, true), (5.5, false)], true);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A boss whose foot touches the blend's contact circle from the rim's side, to a zone either way, is
/// blended over at every angle (row `PF9334`), as one across the circle or whole in the band is. (Under a
/// chamfer the foot a zone past the circle is refused by the Boolean, by name.)
#[test]
fn a_boss_that_touches_the_contact_circle_is_blended_over_at_every_angle() {
    let zone = Document::default().resolution().zone().mm();
    let [past, at, inside] = [-1.0, 0.0, 1.0].map(|k| (On::Boss, 1.0, 10.0 + k * zone));
    let mut wrong = faults(&[past, at, inside], &[(3.0, false)], false);
    wrong.extend(faults(&[at, inside], &[(3.0, true)], false));
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A chamfer as wide as the bar leaves a cone with its apex on the end's plane (row `PF9444`): a bore
/// goes through it, a hole is as deep as before, and a boss ends on it.
#[test]
fn a_chamfer_as_wide_as_the_bar_takes_the_features_of_its_end() {
    let features = [
        (On::Bore, 0.24, 6.219),
        (On::Bore, 1.0, 6.0),
        (On::Bore, 1.0, 0.5),
        (On::Hole, 0.24, 6.219),
        (On::Hole, 1.0, 0.5),
        (On::Boss, 0.24, 6.219),
        (On::Boss, 1.0, 0.5),
    ];
    let wrong = faults(&features, &[(12.0, true)], false);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A cylinder about +z from `base`, its seam `seam` degrees round from +x.
fn upright(base: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let o = Point3::new(base[0], base[1], base[2]);
    let frame = Frame::new(o, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let doc = Document::default();
    let made = scx_make::cylinder(&frame, mm(r), mm(h), &mut PlainCx::new().cx(&doc));
    made.unwrap().body
}

/// Issues 3841 and 4101: a bore's rim on nets blended into a boss beside it takes the whole ring off up
/// to the boss, the middle of the rim under the boss (the bore's seam at 0) or beside it. A disc of 45,
/// 10 high, its bore of 10 on the axis, and a boss of 6 at x = -18, so 2 from the rim; the volumes are
/// those of an integral over the ring, less what stands in the boss.
#[test]
fn a_bore_s_rim_on_nets_is_blended_into_a_boss_wherever_its_seam_lies() {
    let mut wrong = Vec::new();
    for seam in [0.0, 180.0] {
        let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 45.0, 10.0);
        let bored = cut(&disc, &upright([0.0, 0.0, -1.0], 10.0, 12.0, seam));
        let made = union(&bored, &upright([-18.0, 0.0, 5.0], 6.0, 12.0, 35.0));
        // (the integral has the second hole of the table it is from, of 5 through the disc)
        let made = cut(&made, &upright([24.0, 0.0, -1.0], 5.0, 12.0, seam));
        let net = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
        let rim = edge_at(&net, [6.0, 8.0, 10.0]);
        for (size, proofs, want) in [
            ((3.5, true), Proofs::Prove, 60_056.352_647),
            ((2.1, false), Proofs::Sample, 60_419.688_857),
        ] {
            let rims = (&net, [rim, rim]);
            let what = format!("{size:?} at {seam}, {proofs:?}");
            match both_blended(rims, Asked::First, size, WallFoot::Stop, proofs) {
                // (a foot on a net is fitted to the resolution: 1e-5 over the cut's area)
                Ok(o) if (vol(&o) - want).abs() < 2e-3 => {}
                Ok(o) => wrong.push(format!("{what}: {}, not {want}", vol(&o))),
                Err(e) => wrong.push(format!("{what}: {e:.200}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// t2's review 1439J: a boss whose wall is a net over a cylinder's own points, upright (`low` as `high`)
/// or leaning, the middle weights of its lower row halved. How large the weights are changes nothing:
/// all by 1e-14, the leaning wall was taken for an upright one and gave a body of 212 faces that the full
/// check passed. Issue 4710: from 1e-10 on already.
#[test]
fn a_leaning_boss_is_read_alike_whatever_its_weights_size() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let high = std::f64::consts::FRAC_1_SQRT_2;
    let boss = |k: f64, low: f64| {
        let square = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, 0.0],
        ];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (i, [x, y]) in square.into_iter().enumerate() {
            for (z, mid) in [(21.0, low), (27.0, high)] {
                points.push([-2.0 + 7.0 * x, 7.0 * y, z]);
                weights.push(if i % 2 == 1 { k * mid } else { k });
            }
        }
        let quarters = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let u = KnotVector::new(2, quarters).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = Net::new(9, 2, points).unwrap();
        let weights = Net::new(9, 2, weights).unwrap();
        let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        let cap = |z: f64, up: Vec3| Frame::new(Point3::new(-2.0, 0.0, z), up, Vec3::X).unwrap();
        let caps = [cap(21.0, -Vec3::Z), cap(27.0, Vec3::Z)];
        let doc = Document::default();
        let tube = scx_testkit::bodies::net_tube(&net, caps, &doc).unwrap();
        tube.finish(&doc).unwrap().0
    };
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 24.0);
    let (want, _) = truth(2.0, 7.0, 5.0, true);
    let blended = |body: &Brep, size: (f64, bool), proofs: Proofs| {
        let rim = edge_at(body, [0.0, 12.0, 24.0]);
        both_blended((body, [rim; 2]), Asked::First, size, WallFoot::Stop, proofs)
    };
    for k in [1.0, 1e-14] {
        let body = union(&bar, &boss(k, high));
        let upright = vol(&blended(&body, (5.0, true), Proofs::Prove).unwrap());
        assert!((upright - want).abs() < 2e-3, "{k}: {upright}");
    }
    // issue 4710: each size gives one answer at every factor, and only a blend that stays clear of the
    // boss is built: the ring a chamfer of 2 takes off the bar's rim
    let ring = PI * (12.0 * 4.0 - 8.0 / 3.0);
    for k in [1.0, 1e-6, 1e-10, 1e-12, 1e-14] {
        let body = union(&bar, &boss(k, 0.5 * high));
        let whole = vol(&body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let clear = blended(&body, (2.0, true), proofs).unwrap();
            let off = vol(&clear) - (whole - ring);
            assert!(off.abs() < 2e-3, "{k} {proofs:?}: {off}");
            assert_eq!(clear.faces().count(), 6, "{k} {proofs:?}");
            for size in [(4.0, true), (5.0, true), (5.0, false)] {
                let leaning = blended(&body, size, proofs);
                // (a round's refusal names the size that fits)
                let refused = match leaning {
                    Err(InsertError::IntoMaterial { .. }) => size.1,
                    Err(InsertError::TooLarge { fits, .. }) => !size.1 && (fits - 3.0).abs() < 0.02,
                    _ => false,
                };
                let what = leaning.map(|b| b.faces().count());
                assert!(refused, "{k} {size:?} {proofs:?}: {what:?}");
            }
        }
    }
}
