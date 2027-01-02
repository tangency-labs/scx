// Written for solidcorex. Apache-2.0.
//! A flat face moved beside or around another one that lies in its plane (row PF14074). The other one is not passed: it
//! was not asked to go, so it stays where it is, and the moved one gets step walls round it. On bodies of planes alone it
//! was taken along as the top of a boss of height 0, and no message told of it.
//!
//! **Truth.** By hand: the area asked for times the distance, as every outer wall stands along the way the face goes, or
//! leans in the one direction in which the face has the same width everywhere.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::closest_to_point;
use scx_boolean::Imprint;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Motion, PastEnd};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, direct, offset_faces_with};

use crate::sc_b12::{
    block, cut, extrude_in, extrude_xy, face_at, fillet, frame, mm, p3, polygon, sound, union, vol,
    with_cx,
};

const CALLS: [&str; 3] = ["offset", "direct", "local"];
const STYLES: [PastEnd; 3] = [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore];

/// A body, its moved faces each by a point on it and how far it goes, what that adds, and a point on each face that stays.
struct Part {
    name: &'static str,
    body: Brep,
    asks: Vec<([f64; 3], f64)>,
    adds: f64,
    stay: Vec<[f64; 3]>,
}

fn slab(from: [f64; 3], to: [f64; 3]) -> Brep {
    block(from, [0, 1, 2].map(|i| to[i] - from[i]))
}

/// The plate 100 x 100 x 10.
fn plate() -> Brep {
    slab([0.0; 3], [100.0, 100.0, 10.0])
}

/// The top of `b` cut by the outlines of the upright bars over the rectangles `[x, y, x, y]`; nothing under 5 is cut.
fn drawn(b: &Brep, rects: &[[f64; 4]]) -> Brep {
    rects.iter().fold(b.clone(), |b, &[x, y, u, v]| {
        let bar = slab([x, y, 5.0], [u, v, 90.0]);
        with_cx(|cx| scx_boolean::imprint(&b, &bar, Imprint::Edges, cx))
            .unwrap()
            .body
    })
}

const MID: [f64; 4] = [40.0, 40.0, 60.0, 60.0];
const ON: [f64; 3] = [50.0, 50.0, 10.0];
const OUT: [f64; 3] = [95.0, 95.0, 10.0];

fn parts() -> Vec<Part> {
    let part = |name, body, asks: &[([f64; 3], f64)], adds, stay: &[[f64; 3]]| Part {
        name,
        body,
        asks: asks.to_vec(),
        adds,
        stay: stay.to_vec(),
    };
    let one = || drawn(&plate(), &[MID]);
    let two = || drawn(&plate(), &[MID, [70.0, 70.0, 90.0, 90.0]]);
    let ring = || drawn(&plate(), &[[30.0, 30.0, 70.0, 70.0], MID]);
    let (in_ring, other) = ([35.0, 50.0, 10.0], [80.0, 80.0, 10.0]);
    // The top leans by 1 in 4 along x: its length is sqrt(17)/4 for each unit of x.
    let side = [[0.0, 0.0], [100.0, 0.0], [100.0, 35.0], [0.0, 10.0]];
    let upright = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wedge = extrude_in(&upright, polygon(&side), Vec::new(), -100.0, 0.0);
    let long = 17.0_f64.sqrt() / 4.0;
    let boss =
        |b: &Brep, [x, y, u, v]: [f64; 4], h: f64| union(b, &slab([x, y, 5.0], [u, v, 10.0 + h]));
    // A hole in the face that is half level middle and half a boss 5 high.
    let half = || {
        drawn(
            &boss(&plate(), [50.0, 40.0, 60.0, 60.0], 5.0),
            &[[40.0, 40.0, 50.0, 60.0]],
        )
    };
    let pit = || {
        let pocket = slab([50.0, 40.0, 6.0], [60.0, 60.0, 20.0]);
        drawn(&cut(&plate(), &pocket), &[[40.0, 40.0, 50.0, 60.0]])
    };
    // The cut face is a step at the foot of a wall.
    let shelf = || {
        drawn(
            &union(&plate(), &slab([0.0; 3], [20.0, 100.0, 30.0])),
            &[MID],
        )
    };
    // The cut takes a roof 1 thick off but for what lies over stock. All of the left half of the middle is such a roof,
    // and hangs on the right half, which has stock under it past x = 52.
    let hollow = || cut(&plate(), &slab([38.0, 38.0, -1.0], [52.0, 62.0, 9.0]));
    let tunnel = slab([45.0, -5.0, 4.0], [55.0, 105.0, 7.0]);
    vec![
        part("outer up", one(), &[(OUT, 2.0)], 19200.0, &[ON]),
        part("outer up a little", one(), &[(OUT, 0.01)], 96.0, &[ON]),
        part("outer down", one(), &[(OUT, -2.0)], -19200.0, &[ON]),
        part("outer down a little", one(), &[(OUT, -0.01)], -96.0, &[ON]),
        part("middle up", one(), &[(ON, 2.0)], 800.0, &[OUT]),
        part("middle down", one(), &[(ON, -2.0)], -800.0, &[OUT]),
        part(
            "outer up, middle half as far",
            one(),
            &[(OUT, 2.0), (ON, 1.0)],
            19600.0,
            &[],
        ),
        part(
            "outer up, middle down",
            one(),
            &[(OUT, 2.0), (ON, -1.0)],
            18800.0,
            &[],
        ),
        part(
            "outer and middle up",
            one(),
            &[(OUT, 2.0), (ON, 2.0)],
            20000.0,
            &[],
        ),
        part(
            "outer up round two",
            two(),
            &[(OUT, 2.0)],
            18400.0,
            &[ON, other],
        ),
        part(
            "outer down round two",
            two(),
            &[(OUT, -2.0)],
            -18400.0,
            &[ON, other],
        ),
        part("ring up", ring(), &[(in_ring, 2.0)], 2400.0, &[ON, OUT]),
        part("ring down", ring(), &[(in_ring, -2.0)], -2400.0, &[ON, OUT]),
        part(
            "outer up round a ring",
            ring(),
            &[(OUT, 2.0)],
            16800.0,
            &[ON, in_ring],
        ),
        part(
            "middle runs out over the edge",
            drawn(&plate(), &[[40.0, -5.0, 60.0, 60.0]]),
            &[(OUT, 2.0)],
            17600.0,
            &[ON],
        ),
        part(
            "middle in a corner",
            drawn(&plate(), &[[-5.0, -5.0, 60.0, 60.0]]),
            &[(OUT, 2.0)],
            12800.0,
            &[ON],
        ),
        part(
            "leaning up",
            drawn(&wedge, &[MID]),
            &[([90.0, 90.0, 32.5], 2.0)],
            19200.0 * long,
            &[[50.0, 50.0, 22.5]],
        ),
        part(
            "leaning down",
            drawn(&wedge, &[MID]),
            &[([90.0, 90.0, 32.5], -2.0)],
            -19200.0 * long,
            &[[50.0, 50.0, 22.5]],
        ),
        part(
            "a boss beside the middle is passed",
            half(),
            &[(OUT, 8.0)],
            9600.0 * 8.0 + 200.0 * 3.0,
            &[[45.0, 50.0, 10.0]],
        ),
        part(
            "a boss beside the middle is not passed",
            half(),
            &[(OUT, 2.0)],
            19200.0,
            &[[45.0, 50.0, 10.0], [55.0, 50.0, 15.0]],
        ),
        part(
            "a pit beside the middle, up",
            pit(),
            &[(OUT, 2.0)],
            19200.0,
            &[[45.0, 50.0, 10.0], [55.0, 50.0, 6.0]],
        ),
        part(
            "a boss on the middle",
            boss(&one(), [45.0, 45.0, 55.0, 55.0], 5.0),
            &[(OUT, 8.0)],
            9600.0 * 8.0,
            &[[42.0, 42.0, 10.0], [50.0, 50.0, 15.0]],
        ),
        part(
            "a boss elsewhere is passed",
            boss(&one(), [75.0, 75.0, 85.0, 85.0], 5.0),
            &[(OUT, 8.0)],
            9500.0 * 8.0 + 100.0 * 3.0,
            &[ON],
        ),
        part(
            "a tunnel under the middle, down",
            drawn(&cut(&plate(), &tunnel), &[MID]),
            &[(OUT, -2.0)],
            -19200.0,
            &[ON],
        ),
        part(
            "outer and middle down",
            one(),
            &[(OUT, -2.0), (ON, -2.0)],
            -20000.0,
            &[],
        ),
        part(
            "outer down, middle half as far",
            one(),
            &[(OUT, -2.0), (ON, -1.0)],
            -19600.0,
            &[],
        ),
        part(
            "a boss beside the middle, down",
            half(),
            &[(OUT, -2.0)],
            -19200.0,
            &[[45.0, 50.0, 10.0], [55.0, 50.0, 15.0]],
        ),
        part(
            "a pit beside the middle, down",
            pit(),
            &[(OUT, -2.0)],
            -19200.0,
            &[[45.0, 50.0, 10.0], [55.0, 50.0, 6.0]],
        ),
        part(
            "down, a pit beside the middle is passed",
            pit(),
            &[(OUT, -6.0)],
            -9600.0 * 6.0 - 200.0 * 2.0,
            &[[45.0, 50.0, 10.0]],
        ),
        part(
            "over a void, down",
            drawn(&hollow(), &[MID]),
            &[(OUT, -2.0)],
            -19104.0,
            &[ON],
        ),
        part(
            "in two over a void, down",
            drawn(
                &hollow(),
                &[[40.0, 40.0, 50.0, 60.0], [50.0, 40.0, 60.0, 60.0]],
            ),
            &[(OUT, -2.0)],
            -19104.0,
            &[[45.0, 50.0, 10.0], [55.0, 50.0, 10.0]],
        ),
        part("beside a wall, up", shelf(), &[(OUT, 2.0)], 15200.0, &[ON]),
        part(
            "beside a wall, down",
            shelf(),
            &[(OUT, -2.0)],
            -15200.0,
            &[ON],
        ),
        part(
            "a middle 2e-5 high is passed",
            boss(&plate(), MID, 2e-5),
            &[(OUT, 2.0)],
            20000.0 - 400.0 * 2e-5,
            &[],
        ),
        part(
            "a middle 2e-5 deep stays",
            cut(
                &plate(),
                &slab([40.0, 40.0, 10.0 - 2e-5], [60.0, 60.0, 20.0]),
            ),
            &[(OUT, 2.0)],
            19200.0,
            &[[50.0, 50.0, 10.0 - 2e-5]],
        ),
    ]
}

/// The parts whose moved face is the outer one of a flat plate, with the upright corner at the origin rounded by 10: one
/// round face sends the move by another route.
fn rounded() -> Vec<Part> {
    let names = [
        ("outer up", "rounded, outer up"),
        ("outer down", "rounded, outer down"),
        ("outer up round two", "rounded, outer up round two"),
        (
            "a boss beside the middle is not passed",
            "rounded, a boss beside the middle is not passed",
        ),
    ];
    let corner = 100.0 - 25.0 * core::f64::consts::PI;
    let of = |p: Part| {
        let &(_, name) = names.iter().find(|n| n.0 == p.name)?;
        let body = fillet(&p.body, &[[0.0, 0.0, 5.0]], 10.0);
        let adds = p.adds - corner * p.asks[0].1;
        Some(Part {
            name,
            body,
            adds,
            ..p
        })
    };
    parts().into_iter().filter_map(of).collect()
}

/// The part as it is, and as a spline copy of itself, with the faces at the points given.
fn forms(p: &Part) -> [(&'static str, Brep); 2] {
    let nets = scx_bodyq::nurbs_twin(&p.body, &[]).unwrap().body;
    [("planes", p.body.clone()), ("nets", nets)]
}

/// The face of `b` at the place in its list of the face of `p` at `at`.
fn there(p: &Part, b: &Brep, at: [f64; 3]) -> FaceId {
    let f = face_at(&p.body, at);
    let i = p.body.faces().position(|x| x.id() == f).unwrap();
    b.faces().nth(i).unwrap().id()
}

/// Whether the face `f` of `b` runs through the point `at`.
fn lies(b: &Brep, f: FaceId, at: [f64; 3]) -> bool {
    let near = closest_to_point(b, &[f], &[], p3(at), &mut Budget::unlimited(), &Stop::new());
    near.unwrap().unwrap().distance.mm() < 1e-6
}

/// A move made: the body, where the faces that stay went, and the work.
type Made = (Brep, Vec<Vec<FaceId>>, u64);

/// The move by the face offset or, for one face, by the direct move or the local one: the body, where the faces `stay` went, and the work.
fn made(
    call: &str,
    (b, asks, stay): (&Brep, &[(FaceId, f64)], &[FaceId]),
    past: PastEnd,
    (settings, stop): (&Settings, &Stop),
) -> Result<Made, (ErrorKind, String)> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    if call == "offset" {
        let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
        let d = offset_faces_with(b, &asks, Join::Extend, past, cx)
            .map_err(|e| (e.kind(), format!("{e:?}")))?;
        let kept = stay
            .iter()
            .map(|&f| d.changes.faces.kept(f).clone())
            .collect();
        return Ok((d.body, kept, d.report.work));
    }
    let (picks, by) = ([asks[0].0], Motion::Offset(mm(asks[0].1)));
    if call == "direct" {
        let d = direct::move_faces_with(b, &picks, by, past, cx)
            .map_err(|e| (e.kind(), format!("{e:?}")))?;
        let kept = stay
            .iter()
            .map(|&f| d.changes.faces.kept(f).clone())
            .collect();
        return Ok((d.body, kept, d.report.work));
    }
    let d = scx_local::move_faces_with(b, &picks, by, past, cx)
        .map_err(|e| (e.kind(), format!("{e:?}")))?;
    let kept = stay
        .iter()
        .map(|&f| d.changes.faces.kept(f).clone())
        .collect();
    Ok((d.body, kept, d.report.work))
}

/// Every part in every style, by each call, as planes and as nets, under both proof modes: the volume, a clean check, and
/// each face that was not asked for still there under its own name.
#[test]
fn a_face_level_with_the_moved_one_stays() {
    let mut wrong = Vec::new();
    for p in parts().iter().chain(&rounded()) {
        sound(p.name, &p.body);
        let passes = p.name.ends_with("is passed");
        let roof = p.name.ends_with("over a void, down");
        // Refused by name before the rule too; the local move builds them.
        let loud = [
            "a boss beside the middle, down",
            "a pit beside the middle, down",
        ]
        .contains(&p.name);
        for (form, b) in &forms(p) {
            let asks: Vec<_> = p.asks.iter().map(|&(at, d)| (there(p, b, at), d)).collect();
            let stay: Vec<_> = p.stay.iter().map(|&at| there(p, b, at)).collect();
            for (call, past) in CALLS.into_iter().flat_map(|c| STYLES.map(|s| (c, s))) {
                // What Stop leaves past an end is `stops_at_an_end.rs`'s to hold.
                if call != "offset" && asks.len() > 1 || passes && past == PastEnd::Stop {
                    continue;
                }
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{}, {form}, {call}, {past:?}, {proofs:?}", p.name);
                    let settings = Settings::new().with_proofs(proofs);
                    let got = match made(call, (b, &asks, &stay), past, (&settings, &Stop::new())) {
                        Ok(got) => got,
                        // A spline copy of two faces in one plane is refused, as it was before, and the local move
                        // takes no top along and goes through no roof. None of them may be wrong.
                        Err((ErrorKind::Refused | ErrorKind::Unsupported, _))
                            if *form == "nets"
                                || call == "local" && (passes || roof)
                                || call != "local" && loud =>
                        {
                            continue;
                        }
                        Err((_, e)) => {
                            wrong.push(format!("{case}: {e}"));
                            continue;
                        }
                    };
                    let check =
                        with_cx(|cx| scx_check::check(&got.0, cx, scx_check::Scope::Full).unwrap());
                    if !check.is_clean() || got.0.lumps().count() != 1 {
                        wrong.push(format!("{case}: {check:?}"));
                    }
                    let more = vol(&got.0) - vol(b);
                    if (more - p.adds).abs() > 1e-5 {
                        wrong.push(format!("{case}: adds {more} for {}", p.adds));
                    }
                    for (&at, kept) in p.stay.iter().zip(&got.1) {
                        if !matches!(kept[..], [f] if lies(&got.0, f, at)) {
                            wrong.push(format!("{case}: the face at {at:?} is now {kept:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A middle a little higher or lower than the face round it, by more than the resolution: the face passes it or stays
/// under it by its own height. Each move builds, clean.
#[test]
fn a_middle_a_hair_off_the_plane_counts_by_its_height() {
    let mut wrong = Vec::new();
    for high in [1.2e-5, 2e-5, 5e-5, -1.2e-5, -2e-5, -5e-5_f64] {
        let to = slab([40.0, 40.0, 5.0], [60.0, 60.0, 10.0 + high]);
        let body = if high > 0.0 {
            union(&plate(), &to)
        } else {
            cut(
                &plate(),
                &slab([40.0, 40.0, 10.0 + high], [60.0, 60.0, 20.0]),
            )
        };
        let f = face_at(&body, OUT);
        for by in [1.5e-5, 2e-5, 3.5e-5, 1e-4, 0.01, 2.0] {
            for (call, past) in ["offset", "direct"]
                .into_iter()
                .flat_map(|c| STYLES.map(|s| (c, s)))
            {
                let case = format!("{high} high, up by {by}, {call}, {past:?}");
                let settings = Settings::new();
                let got = made(
                    call,
                    (&body, &[(f, by)], &[]),
                    past,
                    (&settings, &Stop::new()),
                );
                let got = match got {
                    Ok(got) => got.0,
                    Err((_, e)) => {
                        wrong.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                let check =
                    with_cx(|cx| scx_check::check(&got, cx, scx_check::Scope::Full).unwrap());
                // Where the face comes to within the resolution of the top, they are one plane, at the top's height.
                let flush = (by - high).abs() <= 1e-5;
                let left = 9600.0 * if flush { high } else { by };
                let filled = if flush {
                    left
                } else {
                    left + 400.0 * (by - high).max(0.0)
                };
                // Over the lowest of these tops Stop may take the top along, as it did: the pit is under 2.5e-5 deep.
                let wants = match past {
                    PastEnd::Stop if high > 0.0 && by - high < 2.5e-5 => vec![left, filled],
                    PastEnd::Stop => vec![left],
                    _ if high > 0.0 => vec![filled],
                    _ => vec![left],
                };
                let more = vol(&got) - vol(&body);
                if !check.is_clean() || wants.iter().all(|want| (more - want).abs() > 1e-5) {
                    wrong.push(format!("{case}: adds {more} for {wants:?}, {check:?}"));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// The plate 50 x 50 x 5 with a middle a step of `high` over or under its top, drawn `times` as large and scaled down,
/// then moved by `to`: a Boolean would close a step of the resolution.
fn stepped(high: f64, times: f64, to: Vec3) -> Brep {
    let plate = extrude_xy(
        polygon(&[[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]]),
        -10.0,
        0.0,
    );
    let middle = polygon(&[[40.0, 40.0], [60.0, 40.0], [60.0, 60.0], [40.0, 60.0]]);
    let high = high * times;
    let big = if high > 0.0 {
        union(&plate, &extrude_xy(middle, -5.0, high))
    } else {
        cut(&plate, &extrude_xy(middle, high, 10.0))
    };
    let small = Affine::uniform_scaling(p3([0.0; 3]), 1.0 / times).unwrap();
    with_cx(|cx| {
        let mut d = big.edit();
        d.transform(&small, cx.doc).unwrap();
        if to != Vec3::ZERO {
            d.transform(&Affine::translation(to), cx.doc).unwrap();
        }
        d.finish(cx.doc).unwrap().0
    })
}

/// A step of exactly the resolution is a step (D190): its top is passed going up and its floor going down, as one a little
/// higher is. Stop leaves the higher one, and refuses the one at the resolution itself by name. So it is far from the origin, where the heights are rounded.
#[test]
fn a_step_of_exactly_the_resolution_is_no_level_middle() {
    let mut wrong = Vec::new();
    for to in [
        [0.0; 3],
        [300.0, -700.0, 1100.0],
        [-9000.0, 5000.0, 7000.3],
        [0.1, 0.2, -4000.7],
    ] {
        for high in [1e-5, -1e-5, 1.01e-5, -1.01e-5_f64] {
            let b = stepped(high, 2.0, Vec3::new(to[0], to[1], to[2]));
            sound(&format!("{high} at {to:?}"), &b);
            let f = face_at(&b, [to[0] + 47.5, to[1] + 47.5, to[2]]);
            let by = 2.0_f64.copysign(high);
            for (call, past) in ["offset", "direct"]
                .into_iter()
                .flat_map(|c| STYLES.map(|s| (c, s)))
            {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{high} at {to:?}, {call}, {past:?}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let got =
                        match made(call, (&b, &[(f, by)], &[]), past, (&settings, &Stop::new())) {
                            Ok(got) => got.0,
                            Err((ErrorKind::Refused, _))
                                if past == PastEnd::Stop && high.abs() < 1.005e-5 =>
                            {
                                continue;
                            }
                            Err((_, e)) => {
                                wrong.push(format!("{case}: {e}"));
                                continue;
                            }
                        };
                    sound(&case, &got);
                    let middle = if past == PastEnd::Stop {
                        0.0
                    } else {
                        100.0 * (by - high)
                    };
                    let (more, want) = (vol(&got) - vol(&b), 2400.0 * by + middle);
                    if (more - want).abs() > 1e-4 {
                        wrong.push(format!("{case}: adds {more} for {want}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// The ring goes up on its least grant and, with one unit less or any part of it, ends as a spent grant and as nothing
/// else. The least grant is no less than the work told. A stop ends it as a stop.
#[test]
fn a_move_beside_a_level_face_is_paid_and_stops() {
    let parts = parts();
    for (name, call) in ["ring up", "outer down"]
        .into_iter()
        .flat_map(|n| ["offset", "direct"].map(|c| (n, c)))
    {
        let p = parts.iter().find(|p| p.name == name).unwrap();
        let asks = [(face_at(&p.body, p.asks[0].0), p.asks[0].1)];
        let run = |grant: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(grant);
            made(
                call,
                (&p.body, &asks, &[]),
                PastEnd::Stop,
                (&settings, stop),
            )
            .map_err(|e| e.0)
        };
        let free = Stop::new();
        let told = run(u64::MAX, &free).unwrap().2;
        let (mut short, mut least) = (0, 2 * told);
        while least - short > 1 {
            let grant = u64::midpoint(short, least);
            match run(grant, &free) {
                Ok(_) => least = grant,
                Err(e) => {
                    assert_eq!(e, ErrorKind::Exhausted, "{name}, {call}, {grant}");
                    short = grant;
                }
            }
        }
        let again = run(least, &free).unwrap();
        assert!(least >= told, "{name}, {call}: {least} for {told}");
        assert!(
            (vol(&again.0) - vol(&p.body) - p.adds).abs() < 1e-5,
            "{name}, {call}"
        );
        for grant in (0..12).map(|k| least * k / 12).chain([least - 1]) {
            assert_eq!(
                run(grant, &free).err(),
                Some(ErrorKind::Exhausted),
                "{name}, {call}, {grant} of {least}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            run(u64::MAX, &stop).err(),
            Some(ErrorKind::Cancelled),
            "{name}, {call}"
        );
    }
}
