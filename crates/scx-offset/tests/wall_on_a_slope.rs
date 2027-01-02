// Written for solidcorex. Apache-2.0.
//! Row PF12109: Offset Face of a block's underside, or of the floor of the same block as a hollow, in two steps. The
//! first stops at the place where a leaning bar goes out through the side, or by the resolution short of it or past
//! it. What is left of the side between the face and the bar's underside is a strip that tapers to nothing, or no
//! strip at all. The next step ran the face along the underside, up to 10.8 mm3 off on a cube of 12. It is right or
//! refused by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_local::{LocalError, LocalRefusal, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The outline `at`, as (x, z), over y from `from` to `to`, going up by `tilt` along y.
fn prism(at: &[[f64; 2]], along: [f64; 2], tilt: f64) -> Brep {
    placed(at, along, tilt, [Vec3::X, Vec3::Y])
}

/// The same with x and y along the two directions given.
fn placed(at: &[[f64; 2]], [from, to]: [f64; 2], tilt: f64, [x, y]: [Vec3; 2]) -> Brep {
    let corners: Vec<Point2> = at.iter().map(|&[x, z]| Point2::new(x, z)).collect();
    let next = corners.iter().cycle().skip(1);
    let segments = corners
        .iter()
        .zip(next)
        .map(|(&start, &end)| Segment::Line { start, end });
    let on = Frame::new(Point3::ORIGIN, -y - Vec3::Z * tilt, x).unwrap();
    run(Proofs::Prove, |cx| {
        let region = Region::new(segments.collect(), vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(-to), mm(-from));
        scx_make::extrude(&region, &on, span, cx).unwrap().body
    })
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// The volume of `b`, its full check clean.
fn size(b: &Brep) -> f64 {
    run(Proofs::Prove, |cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
        let to = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let mut budget = Budget::unlimited();
        scx_mass::volume(b, to, cx.scratch, &mut budget, cx.stop)
            .unwrap()
            .value
    })
}

/// The flat face at the height `z` that looks down (`out` -1) or up, moved up by `by`.
fn up(b: &Brep, out: f64, z: f64, by: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let at = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(p, n)| n.z * out > 0.999_999_9 && (p.z - z).abs() < 1e-7)
    };
    let f = b.faces().find(at).unwrap().id();
    run(proofs, |cx| {
        offset_faces(b, &[(f, mm(out * by))], Join::Extend, cx).map(|m| m.body)
    })
}

#[test]
fn a_face_is_not_offset_along_a_bar_past_what_is_left_of_the_side_beside_it() {
    let mut bad: Vec<String> = Vec::new();
    let (mut on, mut back) = (0, 0);
    // The slope, the rise along y, and how far past the underside's higher end over the side the first step stops.
    for (slope, tilt, past) in [
        (0.05, -1e-5_f64, 0.0),
        (0.2, 1e-4, 0.0),
        (0.4, -1e-5, 0.0),
        (0.4, 4e-6, 4e-6),
        (0.05, -1e-6, -1e-5),
        (0.2, -1e-6, -1e-5),
        (0.4, -1e-6, -1e-5),
        (0.4, 0.0, -1e-5),
    ] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [6.0 + u * c - v * s, 1.5 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(11.0, 0.0), p(11.0, 2.0), p(0.0, 2.0)];
        let bar = prism(&bar, [-4.0, 14.0], tilt);
        let square = [[0.0, 0.0], [14.0, 0.0], [14.0, 14.0], [0.0, 14.0]];
        let block = both(&prism(&square, [0.0, 10.0], 0.0), &bar, BooleanOp::Union);
        let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
        let hollow = both(
            &prism(&stock, [-6.0, 16.0], 0.0),
            &block,
            BooleanOp::Subtract,
        );
        let low = (1.5 + 8.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt();
        let first = low.max(low + 10.0 * tilt) + past;
        for (b, out) in [(&block, -1.0), (&hollow, 1.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let Ok(there) = up(b, out, 0.0, first, proofs) else {
                    // By the resolution short of the place the first step may be refused.
                    assert!(past < 0.0, "{slope} {tilt} {past} {out}");
                    continue;
                };
                for by in [0.02, 0.3, -0.02, -0.3] {
                    let of = format!("{slope} {tilt} {past} {out} {by} {proofs:?}");
                    match up(&there, out, first, by, proofs) {
                        Ok(made) => {
                            let off = size(&made) - size(b) - out * 140.0 * (first + by);
                            if off.abs() > 1e-3 {
                                bad.push(format!("{of}: {off}"));
                            }
                            on += usize::from(by > 0.0);
                        }
                        Err(
                            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                            | OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                MoveRefusal::PassesEnd { .. },
                            ))),
                        ) if by < 0.0 || past < 0.0 => back += 1,
                        Err(e) => bad.push(format!("{of}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    // Every step on from a strip is made, and a step back is refused somewhere: the table asks what it names. Eight steps
    // back that were refused are made, by a face that stops at the side's end.
    assert!(on >= 32 && back >= 24, "{on} {back}");
}

/// The strip ends in a point 0.8 short of the end wall. From there the floor's edge runs along the bar's underside,
/// by less than the resolution off the side's plane, so nothing of the floor stands on the slope yet. Turned half
/// round the first step is made; as drawn it is refused.
#[test]
fn a_strip_that_ends_before_the_end_wall_is_not_passed_along_the_bar() {
    let (s, c) = (fmath::sin(0.4), fmath::cos(0.4));
    let half = core::f64::consts::PI;
    let (x, y) = (fmath::cos(half), fmath::sin(half));
    let round = [Vec3::X * x + Vec3::Y * y, Vec3::Y * x - Vec3::X * y];
    let tilt = 5e-6_f64;
    let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
    let bar = placed(&bar, [-3.0, 15.0], tilt, round);
    let cube = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
    let block = both(
        &placed(&cube, [0.0, 12.0], 0.0, round),
        &bar,
        BooleanOp::Union,
    );
    let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
    let stock = placed(&stock, [-5.0, 20.0], 0.0, round);
    let hollow = both(&stock, &block, BooleanOp::Subtract);
    let low = (1.0 + 7.0 * fmath::tan(0.4)) * (1.0 + tilt * tilt).sqrt();
    let first = low + 12.0 * tilt - 4e-6;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let there = up(&hollow, 1.0, 0.0, first, proofs).unwrap();
        for by in [-0.02, -0.3] {
            match up(&there, 1.0, first, by, proofs) {
                Ok(made) => {
                    let off = size(&made) - size(&hollow) - 144.0 * (first + by);
                    assert!(off.abs() < 1e-3, "{by} {proofs:?}: {off}");
                }
                Err(e) => assert!(
                    matches!(
                        e,
                        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                    ),
                    "{by} {proofs:?}: {e:?}"
                ),
            }
        }
    }
}

/// What a second step made: the volume it is off by from what the first left and the slab asked, or the refusal
/// without the ids it names.
type Made = Result<f64, String>;

/// The flat face at the height `z` that looks down (`out` -1) or up, moved up by `by` by the plain move, the direct
/// move and Offset Face.
fn each(b: &Brep, out: f64, z: f64, by: f64, proofs: Proofs) -> [Made; 3] {
    let at = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(p, n)| n.z * out > 0.999_999_9 && (p.z - z).abs() < 1e-7)
    };
    let f = b.faces().find(at).unwrap().id();
    let go = scx_local::Motion::Translate(Vec3::Z * by);
    let was = size(b);
    let off = |b: Brep| size(&b) - was - out * 140.0 * by;
    let said = |e: String| e.chars().filter(|c| !c.is_ascii_digit()).collect();
    [
        run(proofs, |cx| scx_local::move_faces(b, &[f], go, cx))
            .map(|m| off(m.body))
            .map_err(|e| said(format!("{e:?}"))),
        run(proofs, |cx| scx_offset::direct::move_faces(b, &[f], go, cx))
            .map(|m| off(m.body))
            .map_err(|e| said(format!("{e:?}"))),
        up(b, out, z, by, proofs)
            .map(off)
            .map_err(|e| said(format!("{e:?}"))),
    ]
}

/// The straight edge of `b` along y on the side x = `x`, nearest under or over `z`, that a face aslant to the floor
/// has (`slope`) or the floor itself; divided `at` of the way from its lower end, or from y = 0 where it is level.
fn divided(b: &Brep, x: f64, z: f64, slope: bool, at: impl Fn(f64) -> f64) -> Brep {
    let aslant = |f: scx_brep::FaceId| {
        let n = b
            .face(f)
            .and_then(scx_brep::Face::outward_flat)
            .map(|(_, n)| n);
        n.is_some_and(|n| n.x.abs() > 0.01 && n.z.abs() > 0.01)
    };
    let far = |e: &scx_brep::Edge<'_>| (e.start().point().z - z).abs();
    let e = b
        .edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            let there = [p, q].iter().all(|p| (p.x - x).abs() < 1e-8);
            let level = (p.z - z).abs() < 1e-9 && (q.z - z).abs() < 1e-9;
            let aslant = e.fins().any(|x| aslant(x.face));
            there && (p.y - q.y).abs() > 1.0 && if slope { aslant } else { level }
        })
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap();
    let scx_brep::EdgeShape::Curve { interval, .. } = e.shape() else {
        panic!("no curve")
    };
    let (p, q) = (e.start().point(), e.end().point());
    let up = if (p.z - q.z).abs() > 1e-9 {
        p.z < q.z
    } else {
        p.y < q.y
    };
    let part = at((p.z - q.z).abs());
    let part = if up { part } else { 1.0 - part };
    let mut draft = b.edit();
    let to = interval.min() + (interval.max() - interval.min()) * part;
    draft.split_edge(e.id(), to).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// What each division of the edges of a side at x = `x`, beside the floor at the height `z`, changes in the answers to
/// the next step, by 0.3 back or on, one line each: near the lower end of its edge with the slope by a rise under twice
/// the resolution, in the middle of it, or the floor's own edge near either end. Beside a side that `tapers` a volume
/// that is wrong undivided counts too. With the floor's own edge divided a step may be refused where it is made
/// undivided: what comes after the reading may end at the short piece, and says so. And how many answers were compared.
fn told(
    there: &Brep,
    x: f64,
    z: f64,
    out: f64,
    tapers: bool,
    proofs: Proofs,
) -> (Vec<String>, usize) {
    // By a rise, or where there is none by a part of the length.
    let rise = |up: f64| {
        divided(there, x, z, true, move |high| {
            if high > 1e-9 { up / high } else { up * 1e3 }
        })
    };
    let part = |slope: bool, to: f64| divided(there, x, z, slope, move |_| to);
    let bodies = [
        ("0.5e-5", rise(0.5e-5)),
        ("1.1e-5", rise(1.1e-5)),
        ("1.9e-5", rise(1.9e-5)),
        ("middle", part(true, 0.5)),
        ("floor, first", part(false, 1e-3)),
        ("floor, last", part(false, 1.0 - 1e-3)),
    ];
    let (mut bad, mut asked) = (Vec::new(), 0);
    for by in [-0.3, 0.3] {
        let whole = each(there, out, z, by, proofs);
        for (way, was) in ["move", "direct", "offset"].iter().zip(&whole) {
            if tapers && was.as_ref().is_ok_and(|off| off.abs() > 1e-3) {
                bad.push(format!("{by} {way}: {was:?}"));
            }
        }
        for (at, body) in &bodies {
            let got = each(body, out, z, by, proofs);
            for ((way, got), was) in ["move", "direct", "offset"].iter().zip(&got).zip(&whole) {
                asked += 1;
                let same = match (got, was) {
                    (Ok(a), Ok(b)) => (a - b).abs() < 1e-6,
                    (Err(_), _) if at.starts_with("floor") => true,
                    (a, b) => a == b,
                };
                if !same {
                    bad.push(format!("{by} {way} {at}: {got:?}, not {was:?}"));
                }
            }
        }
    }
    (bad, asked)
}

/// The block's side at x = 14, or its mirror image's at x = 0, tapers from the bar's underside to nothing. An edge of
/// what is left of it is divided, which changes no shape. The answer to the next step is the one the body gives
/// undivided, right or refused by name: divided 1.1e-5 above its lower end, 41 mm^3 too much was left of a step of 42.
#[test]
fn where_an_edge_of_a_side_that_tapers_is_divided_says_nothing_on_the_next_step() {
    let mut bad: Vec<String> = Vec::new();
    let mut asked = 0;
    for (slope, tilt) in [(0.4, -1e-5_f64), (0.2, 1e-4)] {
        for mirrored in [false, true] {
            let x = |x: f64| if mirrored { 14.0 - x } else { x };
            let drawn = |at: &[[f64; 2]], along: [f64; 2], tilt: f64| {
                let mut at: Vec<[f64; 2]> = at.iter().map(|&[u, z]| [x(u), z]).collect();
                if mirrored {
                    at.reverse();
                }
                prism(&at, along, tilt)
            };
            let (s, c) = (fmath::sin(slope), fmath::cos(slope));
            let p = |u: f64, v: f64| [6.0 + u * c - v * s, 1.5 + u * s + v * c];
            let bar = [p(0.0, 0.0), p(11.0, 0.0), p(11.0, 2.0), p(0.0, 2.0)];
            let bar = drawn(&bar, [-4.0, 14.0], tilt);
            let square = [[0.0, 0.0], [14.0, 0.0], [14.0, 14.0], [0.0, 14.0]];
            let block = both(&drawn(&square, [0.0, 10.0], 0.0), &bar, BooleanOp::Union);
            let stock = [[-11.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-11.0, 25.0]];
            let stock = drawn(&stock, [-6.0, 16.0], 0.0);
            let hollow = both(&stock, &block, BooleanOp::Subtract);
            let low = (1.5 + 8.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt();
            let first = low.max(low + 10.0 * tilt);
            for (b, out) in [(&block, -1.0), (&hollow, 1.0)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let there = up(b, out, 0.0, first, proofs).unwrap();
                    let (not, n) = told(&there, x(14.0), first, out, true, proofs);
                    let of = format!("{slope} {tilt} {mirrored} {out} {proofs:?}");
                    bad.extend(not.into_iter().map(|l| format!("{of} {l}")));
                    asked += n;
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} {bad:#?}", bad.len());
    assert_eq!(asked, 576);
}

/// The same of a step 0.01 high all along, on ground that climbs from its foot at 0.4: its side closes at once.
#[test]
fn where_an_edge_of_an_even_side_is_divided_says_nothing_on_the_next_step() {
    let high = 0.01;
    let wide = [0.0, 12.0];
    let base = prism(
        &[[0.0, -5.0], [20.0, -5.0], [20.0, 10.0], [0.0, 10.0]],
        wide,
        0.0,
    );
    let over = [
        [0.0, high],
        [12.0, high],
        [12.0, 0.0],
        [21.0, 9.0 * fmath::tan(0.4)],
        [21.0, 14.0],
        [0.0, 14.0],
    ];
    let step = both(&base, &prism(&over, [-1.0, 13.0], 0.0), BooleanOp::Subtract);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (bad, _) = told(&step, 12.0, high, 1.0, false, proofs);
        assert!(bad.is_empty(), "{proofs:?} {bad:#?}");
    }
}

/// The bar's underside is two faces in one plane, parted by a line across it that meets the block's side a rise of
/// under twice the resolution above the lower end of what is left of that side. The first step went 4e-6 past the
/// place, so the corner there is that far off the line of the two edges. The step back is right or refused by name:
/// 2.2 mm^3 too much was cut from the block, or left in the hollow.
#[test]
fn a_bar_parted_beside_the_end_of_the_side_is_not_followed() {
    let (slope, tilt) = (0.2, -1e-4_f64);
    let (s, c) = (fmath::sin(slope), fmath::cos(slope));
    let p = |u: f64, v: f64| [6.0 + u * c - v * s, 1.5 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(11.0, 0.0), p(11.0, 2.0), p(0.0, 2.0)];
    let bar = prism(&bar, [-4.0, 14.0], tilt);
    let square = [[0.0, 0.0], [14.0, 0.0], [14.0, 14.0], [0.0, 14.0]];
    let block = both(&prism(&square, [0.0, 10.0], 0.0), &bar, BooleanOp::Union);
    let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
    let stock = prism(&stock, [-6.0, 16.0], 0.0);
    let hollow = both(&stock, &block, BooleanOp::Subtract);
    let first = (1.5 + 8.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt() + 4e-6;
    for (b, out) in [(&block, -1.0), (&hollow, 1.0)] {
        let there = up(b, out, 0.0, first, Proofs::Prove).unwrap();
        for rise in [0.5e-5, 1.1e-5] {
            // The corner a division makes there, and from it straight up the underside to the bar's end.
            let cut = divided(&there, 14.0, first, true, |high| rise / high);
            let old = |p: Point3| there.vertices().any(|v| (v.point() - p).length() < 1e-9);
            let at = cut.vertices().map(scx_brep::Vertex::point);
            let at = at.into_iter().find(|&p| !old(p)).unwrap();
            let to = at + Vec3::new(1.0, 0.0, s / c) * (6.0 + 11.0 * c - at.x);
            let mid = at + (to - at) * 0.5;
            let under = there.faces().find(|f| {
                let on = |q: Point3| {
                    let flat = f.outward_flat();
                    flat.is_some_and(|(p, n)| n.x.abs() > 0.01 && (q - p).dot(n).abs() < 1e-7)
                };
                on(at) && on(to) && on(mid)
            });
            let line = scx_curve::Curve::Line(scx_curve::Line::through(at, to).unwrap());
            let line = scx_boolean::Cut::over(line, Extent1d::new(0.0, 1.0).unwrap());
            let parted = run(Proofs::Prove, |cx| {
                scx_boolean::imprint_curves(&there, under.unwrap().id(), &[line], cx)
            });
            let parted = parted.unwrap().done.body;
            assert_eq!(parted.faces().len(), there.faces().len() + 1);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for got in each(&parted, out, first, -0.3, proofs) {
                    assert!(
                        got.as_ref().map_or(true, |off| off.abs() < 1e-3),
                        "{out} {rise} {proofs:?}: {got:?}"
                    );
                }
            }
        }
    }
}
