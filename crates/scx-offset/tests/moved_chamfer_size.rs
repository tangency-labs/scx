// Written for solidcorex. Apache-2.0.
//! Row `PF13486` (#4184, rulings D214 and D216): a chamfer beside a moved face keeps its size, whoever made it.
//! What a move makes is compared with the same part drawn at its new size and chamfered afresh.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{Chamfer, Size};
use scx_brep::op::{Cx, NoChamfer, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Motion, MoveOptions, MovedChamfers};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Corner, Region};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};

use crate::chamfer_shape::sheet_on_net;
use crate::sc_b11::{
    at, blended, block, chamfer, cut, cylinder, edges_at, extrude_in, face_at, fillet, frame, mm,
    polygon, sound, vol, with_cx,
};

/// The three ways to move a face.
const CALLS: [&str; 3] = ["local", "direct", "offset"];

type Made = Result<(Brep, Vec<Warning>), String>;

fn moved(b: &Brep, faces: &[FaceId], by: Motion, options: MoveOptions, call: &str) -> Made {
    with_cx(|cx| {
        let made = match (call, by) {
            ("local", _) => scx_local::move_faces_with(b, faces, by, options, cx)
                .map(|d| (d.body, d.report.warnings))
                .map_err(|e| format!("{e:?}")),
            ("direct", _) => scx_offset::direct::move_faces_with(b, faces, by, options, cx)
                .map(|d| (d.body, d.report.warnings))
                .map_err(|e| format!("{e:?}")),
            (_, Motion::Offset(d)) => {
                let asks: Vec<_> = faces.iter().map(|&f| (f, d)).collect();
                scx_offset::offset_faces_with(b, &asks, Join::Extend, options, cx)
                    .map(|d| (d.body, d.report.warnings))
                    .map_err(|e| format!("{e:?}"))
            }
            _ => Err("no such call".to_owned()),
        };
        made.map_err(|e| e.chars().take(300).collect())
    })
}

/// A profile in y and z drawn along x from 0 to 40.
fn along_x(profile: &[[f64; 2]]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, polygon(profile), Vec::new(), 0.0, 40.0)
}

/// A block 90 x 60 at z 0 with walls leaning in by `degrees`, drawn from `z0` to 25, its uprights sharp or round
/// by 8, chamfered by 1.5 round its foot.
fn foot(degrees: f64, round: bool, z0: f64) -> Brep {
    let angle = degrees * (PI / 180.0);
    let out = |z: f64| fmath::tan(angle) * z;
    let (x, y) = (45.0 + out(z0), 30.0 + out(z0));
    let b = with_cx(|cx| {
        let outline = polygon(&[[-x, -y], [x, -y], [x, y], [-x, y]]);
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        scx_taper::extrude(
            &region,
            &at([0.0, 0.0, z0]),
            Span::new(mm(0.0), mm(25.0 - z0)),
            Taper::new(-angle, Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    });
    let mid = 0.5 * (25.0 + z0);
    let b = if round {
        let ps: Vec<[f64; 3]> = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
            .iter()
            .map(|[p, q]| [p * (45.0 + out(mid)), q * (30.0 + out(mid)), mid])
            .collect();
        fillet(&b, &ps, 8.0)
    } else {
        b
    };
    chamfer(
        &b,
        &[[0.0, -y, z0], [0.0, y, z0], [x, 0.0, z0], [-x, 0.0, z0]],
        1.5,
    )
}

fn uneven(b: &Brep, edge: [f64; 3], on: [f64; 3], [first, second]: [f64; 2]) -> Brep {
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(first),
        second: mm(second),
        along: face_at(b, on),
    });
    blended(b, edges_at(b, &[edge]), size, Section::Chord)
}

/// A part whose face at `face(h)` stands at the height `h` along `out`, and the heights it is moved between.
struct Part {
    name: &'static str,
    make: Box<dyn Fn(f64) -> Brep>,
    /// A point of the face to move, of the part as drawn at 0.
    face: [f64; 3],
    out: Vec3,
    far: [f64; 2],
}

fn part(
    name: &'static str,
    face: [f64; 3],
    out: Vec3,
    far: [f64; 2],
    make: impl Fn(f64) -> Brep + 'static,
) -> Part {
    Part {
        name,
        make: Box::new(make),
        face,
        out,
        far,
    }
}

fn boxed(h: f64) -> Brep {
    block([0.0; 3], [40.0, 30.0, 20.0 + h])
}

const TOP: [f64; 3] = [20.0, 15.0, 20.0];

fn parts() -> Vec<Part> {
    let up = Vec3::Z;
    let mut all = vec![
        part("box 1.5", TOP, up, [1.0, -1.0], |h| {
            chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5)
        }),
        part("box 1x2", TOP, up, [1.0, -1.0], |h| {
            uneven(
                &boxed(h),
                [20.0, 0.0, 20.0 + h],
                [20.0, 15.0, 20.0 + h],
                [1.0, 2.0],
            )
        }),
        part(
            "box 1.5, side moved",
            [20.0, 0.0, 9.0],
            -Vec3::Y,
            [1.0, -1.0],
            |h| {
                chamfer(
                    &block([0.0, -h, 0.0], [40.0, 30.0 + h, 20.0]),
                    &[[20.0, -h, 20.0]],
                    1.5,
                )
            },
        ),
        part("box 1.5, far", TOP, up, [25.0, -12.0], |h| {
            chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5)
        }),
        part("box, a round opposite", TOP, up, [1.0, -1.0], |h| {
            let z = 20.0 + h;
            let b = fillet(&boxed(h), &[[20.0, 30.0, z]], 2.0);
            chamfer(&b, &[[20.0, 0.0, z]], 1.5)
        }),
        part("box, upright rounds", TOP, up, [1.0, -1.0], |h| {
            let z = 20.0 + h;
            let b = fillet(&boxed(h), &[[0.0, 0.0, 9.0], [40.0, 0.0, 9.0]], 4.0);
            chamfer(&b, &[[20.0, 0.0, z]], 1.5)
        }),
        part(
            "box, a round across the strip's end",
            TOP,
            up,
            [1.0, -1.0],
            |h| {
                let z = 20.0 + h;
                let b = chamfer(&boxed(h), &[[20.0, 0.0, z]], 1.5);
                fillet(&b, &[[0.0, 15.0, z]], 1.0)
            },
        ),
        part("box, rim cut", TOP, up, [1.0, -1.0], |h| rim(h, 1.5)),
        part("box, rim cut, far", TOP, up, [25.0, -12.0], |h| rim(h, 1.5)),
        part(
            "box, rim cut, side moved",
            [20.0, 0.0, 9.0],
            -Vec3::Y,
            [1.0, -1.0],
            |h| {
                let b = block([0.0, -h, 0.0], [40.0, 30.0 + h, 20.0]);
                let ps = [
                    [20.0, -h, 20.0],
                    [20.0, 30.0, 20.0],
                    [0.0, 15.0, 20.0],
                    [40.0, 15.0, 20.0],
                ];
                chamfer(&b, &ps, 1.5)
            },
        ),
        part("box, all edges cut", TOP, up, [1.0, -1.0], |h| {
            let b = boxed(h);
            let all = b.edges().map(scx_brep::Edge::id).collect();
            blended(
                &b,
                all,
                Size::Chamfer(Chamfer::Equal(mm(1.5))),
                Section::Chord,
            )
        }),
        part("box, three edges of a corner", TOP, up, [1.0, -1.0], |h| {
            let z = 20.0 + h;
            chamfer(
                &boxed(h),
                &[[20.0, 0.0, z], [0.0, 15.0, z], [0.0, 0.0, 9.0]],
                1.5,
            )
        }),
        part(
            "box 1.5, hole through the strip",
            TOP,
            up,
            [1.0, -1.0],
            |h| {
                let b = chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5);
                cut(&b, &cylinder([20.0, 0.0, -1.0], [0.0, 0.0, 1.0], 3.0, 60.0))
            },
        ),
        part(
            "box 1.5, hole inside the strip",
            TOP,
            up,
            [1.0, -1.0],
            |h| {
                let b = chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5);
                cut(
                    &b,
                    &cylinder([20.0, 0.75, -1.0], [0.0, 0.0, 1.0], 0.3, 60.0),
                )
            },
        ),
        part(
            "box 1.5, slot across",
            [5.0, 15.0, 20.0],
            up,
            [1.0, -1.0],
            |h| {
                let b = chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5);
                cut(&b, &block([18.0, -1.0, 15.0], [4.0, 20.0, 60.0]))
            },
        ),
        part("box 1.5, pocket passed", TOP, up, [1.0, -2.0], |h| {
            let b = chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5);
            cut(&b, &block([10.0, 20.0, 17.0], [4.0, 4.0, 60.0]))
        }),
        part("box 1.5, hole in the side", TOP, up, [1.0, -1.0], |h| {
            let b = chamfer(&boxed(h), &[[20.0, 0.0, 20.0 + h]], 1.5);
            cut(
                &b,
                &cylinder([20.0, -1.0, 16.5], [0.0, 1.0, 0.0], 1.5, 60.0),
            )
        }),
        part("rod rim", [0.0, 0.0, 30.0], up, [1.0, -1.0], |h| {
            let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 30.0 + h);
            chamfer(&rod, &[[20.0, 0.0, 30.0 + h]], 1.5)
        }),
        part("cone rim", [0.0, 0.0, 30.0], up, [1.0, -1.0], |h| {
            let cone = with_cx(|cx| {
                scx_make::cone(
                    &at([0.0; 3]),
                    [mm(20.0), mm(10.0 - h / 3.0)],
                    mm(30.0 + h),
                    cx,
                )
                .unwrap()
                .body
            });
            chamfer(&cone, &[[10.0 - h / 3.0, 0.0, 30.0 + h]], 1.5)
        }),
        part("bore rim", [5.0, 5.0, 20.0], up, [1.0, -1.0], |h| {
            let b = cut(
                &boxed(h),
                &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 4.0, 60.0),
            );
            chamfer(&b, &[[24.0, 15.0, 20.0 + h]], 1.5)
        }),
        part(
            "inside corner 1.5",
            [20.0, 20.0, 5.0],
            up,
            [1.0, -1.0],
            |h| {
                along_x(&[
                    [0.0, 0.0],
                    [30.0, 0.0],
                    [30.0, 5.0 + h],
                    [11.5, 5.0 + h],
                    [10.0, 6.5 + h],
                    [10.0, 20.0],
                    [0.0, 20.0],
                ])
            },
        ),
    ];
    for (name, lean, round) in [
        ("foot 0", 0.0, false),
        ("foot 0 R8", 0.0, true),
        ("foot 4", 4.0, false),
        ("foot -4", -4.0, false),
        ("foot 4 R8", 4.0, true),
        ("foot -4 R8", -4.0, true),
    ] {
        all.push(part(name, [0.0; 3], -Vec3::Z, [1.0, -1.0], move |h| {
            foot(lean, round, -h)
        }));
    }
    all
}

fn rim(h: f64, d: f64) -> Brep {
    let z = 20.0 + h;
    let ps = [
        [20.0, 0.0, z],
        [20.0, 30.0, z],
        [0.0, 15.0, z],
        [40.0, 15.0, z],
    ];
    chamfer(&boxed(h), &ps, d)
}

/// What a body is made of, whatever the order of its parts: how many faces of each kind, and where its
/// corners are.
fn made_of(b: &Brep) -> (Vec<&'static str>, Vec<Point3>) {
    let mut kinds: Vec<&'static str> = b
        .faces()
        .map(|f| match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            _ => "other",
        })
        .collect();
    kinds.sort_unstable();
    (kinds, b.vertices().map(scx_brep::Vertex::point).collect())
}

/// Why `a` is not the body `b`, if it isn't.
fn unlike(a: &Brep, b: &Brep) -> Option<String> {
    let (va, vb) = (vol(a), vol(b));
    if (va - vb).abs() > 1e-6 * vb {
        return Some(format!("volume {va:.6}, not {vb:.6}"));
    }
    let ((ka, pa), (kb, pb)) = (made_of(a), made_of(b));
    if ka != kb {
        return Some(format!("faces {ka:?}, not {kb:?}"));
    }
    // one point more on a hole's rim is no other shape
    let (e, f) = (a.edges().len(), b.edges().len());
    if (e, pa.len()) != (f, pb.len()) && (e, pa.len()) != (f + 1, pb.len() + 1) {
        return Some(format!(
            "{} edges and {} corners, not {} and {}",
            a.edges().len(),
            pa.len(),
            b.edges().len(),
            pb.len()
        ));
    }
    // that point apart
    let one = usize::from(pa.len() > pb.len());
    let mut far: Vec<f64> = pa
        .iter()
        .map(|p| {
            pb.iter()
                .map(|q| p.distance(*q))
                .fold(f64::INFINITY, f64::min)
        })
        .collect();
    far.sort_by(f64::total_cmp);
    let far = far.iter().rev().nth(one).copied().unwrap_or(0.0);
    (far > 2e-5).then(|| format!("a corner {far:e} off"))
}

/// Whether the call `call` leaves the part `name` as it was refused or made without the choice. The local move carries no
/// round, and a chain of chamfers stored as blends round a leaning corner is not its business nor the offset's. The
/// direct move has that chain at 4 degrees, and refuses it at -4.
fn not_its_own(name: &str, call: &str) -> bool {
    match name {
        "foot 4 R8" => call != "direct",
        "foot -4 R8" => true,
        _ => call == "local" && name.contains("a round"),
    }
}

/// Every part, moved out and in by each call, by a distance and by a vector, is the part drawn at its new size. The move
/// says nothing that it doesn't say where the strip keeps its plane.
#[test]
fn a_moved_part_is_the_part_drawn_at_its_new_size() {
    let mut wrong = Vec::new();
    for p in parts() {
        let b = (p.make)(0.0);
        let f = face_at(&b, p.face);
        for far in p.far {
            let want = (p.make)(far);
            for (how, by) in [
                ("distance", Motion::Offset(mm(far))),
                ("vector", Motion::Translate(p.out * far)),
            ] {
                for call in CALLS {
                    if call == "offset" && how == "vector" || not_its_own(p.name, call) {
                        continue;
                    }
                    let got = moved(&b, &[f], by, MoveOptions::default(), call);
                    let why = match &got {
                        Err(e) => Some(e.clone()),
                        Ok((got, said)) => {
                            let plain = MoveOptions::default().chamfers(MovedChamfers::KeepPlane);
                            let before =
                                moved(&b, &[f], by, plain, call).map_or(Vec::new(), |m| m.1);
                            let new: Vec<_> = said
                                .iter()
                                .filter(|w| !before.iter().any(|v| v.kind == w.kind))
                                .collect();
                            unlike(got, &want)
                                .or_else(|| (!new.is_empty()).then(|| format!("{new:?}")))
                        }
                    };
                    if let Some(why) = why {
                        wrong.push(format!("{}, {far}, {how}, {call}: {why}", p.name));
                    } else if let Ok((got, _)) = &got {
                        sound(p.name, got);
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The foot of a block with walls leaning in by 4 degrees and uprights rounded by 8, its chamfer of 1.5 stored as blends. Moved 1 out
/// and 1 in it is the foot drawn there and chamfered afresh, or the move is refused by name: no call carries the
/// chamfer on at its slope, which would give 144750.2995 and 134901.7569. The direct move makes it.
#[test]
fn a_drafted_foot_keeps_its_chamfer_or_is_refused() {
    let b = foot(4.0, true, 0.0);
    let pick = [face_at(&b, [0.0; 3])];
    for (far, want) in [(1.0, 145_310.468_3), (-1.0, 134_618.366_1)] {
        for call in CALLS {
            let by = Motion::Offset(mm(far));
            match moved(&b, &pick, by, MoveOptions::default(), call) {
                Ok((got, _)) => {
                    let v = vol(&got);
                    assert!((v - want).abs() < 1e-3, "{far}, {call}: {v}");
                    sound(call, &got);
                }
                Err(e) => {
                    assert_ne!(call, "direct", "{far}: {e}");
                    let named = ["ChamferSize", "why: Chain", "TouchesBlend"];
                    assert!(named.iter().any(|n| e.contains(n)), "{far}, {call}: {e}");
                }
            }
        }
    }
}

/// The stored strips of that foot are asked where they stand: a body in which nothing moved is not the move, and is refused by the
/// name of the first strip that isn't in its place.
#[test]
fn a_stored_chamfer_out_of_its_place_is_refused_by_name() {
    let b = foot(4.0, true, 0.0);
    let asks = [(face_at(&b, [0.0; 3]), Motion::Offset(mm(1.0)))];
    with_cx(|cx| {
        let mut budget = cx.budget();
        let kept = scx_local::kept_strips(&b, &asks, &mut budget, cx).unwrap();
        assert!(kept.strips.is_empty());
        // the four straight pieces; those round the leaning uprights are not asked
        assert_eq!(kept.stored.len(), 4);
        let still = (&b, &scx_brep::Changes::default());
        let e = scx_local::stored_kept_their_size(still, &kept.stored, &mut budget, cx.stop);
        assert!(format!("{:?}", e.unwrap_err()).contains("ChamferSize"));
    });
}

/// Left in its plane, by choice or in a move saved before there was one, the strip gets wider or narrower: a
/// setback of 1.5 is 2.5 on the top once that has gone 1 out, and 0.5 once it has gone 1 in.
#[test]
fn a_strip_stays_in_its_plane_where_that_is_asked() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = face_at(&b, TOP);
    let keep = MoveOptions::default().chamfers(MovedChamfers::KeepPlane);
    for (far, want) in [(1.0, 25200.0 - 125.0), (-1.0, 22800.0 - 5.0)] {
        for call in CALLS {
            for options in [
                keep,
                MoveOptions::as_saved(),
                scx_local::PastEnd::AsBefore.into(),
            ] {
                let by = Motion::Offset(mm(far));
                let (got, said) = moved(&b, &[top], by, options, call).unwrap();
                assert!(
                    (vol(&got) - want).abs() < 1e-6,
                    "{far}, {call}: {}",
                    vol(&got)
                );
                assert!(said.is_empty(), "{said:?}");
                sound(call, &got);
            }
        }
    }
}

/// The codes a feature saves, and the one that has none.
#[test]
fn a_saved_choice_is_read_back() {
    for c in MovedChamfers::OFFERED {
        assert_eq!(MovedChamfers::from_code(Some(c.code())), Some(c));
    }
    assert_eq!(
        MovedChamfers::from_code(None),
        Some(MovedChamfers::KeepPlane)
    );
    assert_eq!(MovedChamfers::from_code(Some("?")), None);
    assert_eq!(MoveOptions::as_saved().chamfers, MovedChamfers::KeepPlane);
}

/// A slope of 8 on the 20 high box takes two fifths of its side: it may be a chamfer or a face of its own. It
/// keeps its plane, and the warning names it and the two faces.
#[test]
fn an_unclear_strip_keeps_its_plane_and_is_named() {
    let d = 8.0;
    let b = along_x(&[
        [d, 20.0],
        [0.0, 20.0 - d],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ]);
    let (top, side) = (face_at(&b, TOP), face_at(&b, [20.0, 0.0, 5.0]));
    let strip = face_at(&b, [20.0, 0.5 * d, 20.0 - 0.5 * d]);
    for (pick, other) in [(top, side), (side, top)] {
        for call in CALLS {
            let by = Motion::Offset(mm(1.0));
            let (got, said) = moved(&b, &[pick], by, MoveOptions::default(), call).unwrap();
            let size = if pick == top {
                40.0 * 30.0 * 21.0
            } else {
                40.0 * 31.0 * 20.0
            };
            let want = size - 40.0 * 0.5 * 81.0;
            assert!((vol(&got) - want).abs() < 1e-6, "{call}: {}", vol(&got));
            let [w] = said.as_slice() else {
                panic!("{call}: {said:?}");
            };
            let WarningKind::StripKeptPlane { between, why } = w.kind else {
                panic!("{call}: {said:?}");
            };
            assert_eq!(w.entity, strip.into());
            assert_eq!(why, NoChamfer::Wide);
            assert!(
                between.contains(&pick) && between.contains(&other),
                "{between:?}"
            );
            sound(call, &got);
        }
    }
}

/// The end of a hexagonal bar moves and says nothing: its six sides are unclear between each other, not beside the
/// end. One of the sides moved names the two beside it.
#[test]
fn a_hexagonal_bar_is_named_only_where_a_side_moves() {
    let hexagon: Vec<[f64; 2]> = (0..6)
        .map(|k| f64::from(k) * PI / 3.0)
        .map(|a| [10.0 * fmath::cos(a), 10.0 * fmath::sin(a)])
        .collect();
    let b = along_x(&hexagon);
    let side = face_at(&b, [20.0, 0.0, 10.0 * fmath::sin(PI / 3.0)]);
    for (pick, want) in [(face_at(&b, [40.0, 0.0, 0.0]), 0), (side, 2)] {
        for call in CALLS {
            for far in [0.5, -0.5] {
                let by = Motion::Offset(mm(far));
                let (got, said) = moved(&b, &[pick], by, MoveOptions::default(), call).unwrap();
                assert_eq!(said.len(), want, "{call}: {said:?}");
                let named = |w: &Warning| matches!(w.kind, WarningKind::StripKeptPlane { .. });
                assert!(said.iter().all(named), "{said:?}");
                assert_eq!(got.faces().len(), 8);
                sound(call, &got);
            }
        }
    }
}

/// A square bar 10 wide, 40 long, cut by `c` along all four edges. The narrower of its two kinds of faces are the chamfers:
/// the cuts at 2.92, and at 2.94 the lands between them. One face moved 0.1 out takes the two strips beside it along where those are the
/// chamfers; else they keep their planes and are named. Read as a bar square to its cuts, it is `(10 - c) sqrt 2` wide
/// and its lands are cuts by `(10 - 2 c) / sqrt 2`. Volumes by hand: the section times 40.
#[test]
fn of_a_square_bar_the_narrower_faces_keep_their_size() {
    let root = 2.0_f64.sqrt();
    for c in [2.92, 2.94] {
        let b = along_x(&[
            [c, 0.0],
            [10.0 - c, 0.0],
            [10.0, c],
            [10.0, 10.0 - c],
            [10.0 - c, 10.0],
            [c, 10.0],
            [0.0, 10.0 - c],
            [0.0, c],
        ]);
        let cuts_go = c < 2.93;
        for (at, wide, cut, goes) in [
            ([20.0, 5.0, 10.0], 10.0, c, cuts_go),
            (
                [20.0, 0.5 * c, 0.5 * c],
                (10.0 - c) * root,
                (10.0 - 2.0 * c) / root,
                !cuts_go,
            ),
        ] {
            let d = 0.1;
            let beside = if goes { cut } else { cut + d };
            let want = 40.0 * (wide * (wide + d) - cut * cut - beside * beside);
            for call in CALLS {
                let by = Motion::Offset(mm(d));
                let pick = [face_at(&b, at)];
                let (got, said) = moved(&b, &pick, by, MoveOptions::default(), call).unwrap();
                let case = format!("{c}, {at:?}, {call}");
                assert!((vol(&got) - want).abs() < 1e-6, "{case}: {}", vol(&got));
                let named = (said.iter())
                    .filter(|w| matches!(w.kind, WarningKind::StripKeptPlane { .. }))
                    .count();
                assert_eq!(named, if goes { 0 } else { 2 }, "{case}: {said:?}");
                sound(&case, &got);
            }
        }
    }
}

/// The top turned about a line along x through its middle, by 3 degrees either way: the strip stands at 1.5 from
/// the new edge on both faces.
#[test]
fn a_strip_beside_a_turned_face_keeps_its_setbacks() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = face_at(&b, TOP);
    for degrees in [3.0, -3.0] {
        let a = degrees * PI / 180.0;
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        // right-handed about +x: y goes to z
        let z = |y: f64| 20.0 + (y - 15.0) * sin / cos;
        let want = along_x(&[
            [1.5 * cos, z(0.0) + 1.5 * sin],
            [0.0, z(0.0) - 1.5],
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, z(30.0)],
        ]);
        let by = Motion::Rotate {
            point: Point3::new(0.0, 15.0, 20.0),
            axis: scx_num::vector3d::UnitVec3::X,
            angle: a,
        };
        for call in ["local", "direct"] {
            let (got, said) = moved(&b, &[top], by, MoveOptions::default(), call).unwrap();
            assert_eq!(unlike(&got, &want), None, "{degrees}, {call}");
            assert!(said.is_empty(), "{said:?}");
            sound(call, &got);
        }
    }
}

/// Spline copies of the parts come out at the same volume with as many faces. The offset and the direct move take
/// every one; the local one has no round.
#[test]
fn a_spline_copy_is_moved_as_its_part() {
    let mut wrong = Vec::new();
    for p in parts() {
        if p.name.ends_with("R8") {
            continue;
        }
        let net = scx_bodyq::nurbs_twin(&(p.make)(0.0), &[]).unwrap().body;
        let f = face_at(&net, p.face);
        for far in p.far {
            let want = (p.make)(far);
            for call in CALLS {
                if not_its_own(p.name, call) {
                    continue;
                }
                let by = Motion::Offset(mm(far));
                let got = moved(&net, &[f], by, MoveOptions::default(), call);
                // The edge of the strip runs into the hole: on splines the offset has no step for that, and names
                // the face.
                if p.name.ends_with("hole in the side") && far < 0.0 && call != "local" {
                    assert!(
                        got.is_err_and(|e| e.contains("LoopCrossesItself")),
                        "{call}"
                    );
                    continue;
                }
                match got {
                    Err(e) => wrong.push(format!("{}, {far}, {call}: {e}", p.name)),
                    Ok((got, _)) => {
                        // its flat nets and its cones are read as what they are, so nothing rests on places alone
                        if owes_the_reading(&got) {
                            wrong.push(format!("{}, {far}, {call}: a proof owed", p.name));
                        }
                        sound(p.name, &got);
                        let (v, w) = (vol(&got), vol(&want));
                        if (v - w).abs() > 1e-5 * w || got.faces().len() != want.faces().len() {
                            let n = got.faces().len();
                            wrong.push(format!(
                                "{}, {far}, {call}: {v}, {n} faces, not {w}",
                                p.name
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Whether the body says that a strip's shape was read at places and not proved.
fn owes_the_reading(b: &Brep) -> bool {
    let owed = Owed::StripShapeRead;
    b.noted().contains(&Basis::Sampled { owed })
}

/// A spline top that bulges in its middle goes 1 up with the strip beside it. The bulge stands between two places where the strip
/// was read, for all the move knows, and under Prove the result says so; under Sample it says nothing. With the same net
/// flat nothing is owed. Either way the body grows by 1 over its ground, 40 by 30.
#[test]
fn a_strip_read_beside_a_bulge_is_said_under_prove_alone() {
    let plain = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = [face_at(&plain, [20.0, 15.0, 20.0])];
    let across = [Vec3::new(0.0, 1.5, 20.0), Vec3::new(0.0, 28.5, 0.0)];
    for up in [0.0, 0.8] {
        let bulge = |i: usize, j: usize| Vec3::Z * if (i, j) == (4, 6) { up } else { 0.0 };
        let b = sheet_on_net(&plain, &top, across, bulge);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for call in ["local", "direct"] {
                let (doc, stop) = (Document::default(), Stop::new());
                let settings = Settings::new().with_proofs(proofs);
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let by = Motion::Translate(Vec3::Z);
                let got = if call == "local" {
                    scx_local::move_faces(&b, &top, by, cx).unwrap().body
                } else {
                    scx_offset::direct::move_faces(&b, &top, by, cx)
                        .unwrap()
                        .body
                };
                let case = format!("{up}, {proofs:?}, {call}");
                let grown = vol(&got) - vol(&b);
                assert!((grown - 1200.0).abs() < 1e-5, "{case}: {grown}");
                let want = up > 0.0 && proofs == Proofs::Prove;
                assert_eq!(owes_the_reading(&got), want, "{case}: {:?}", got.noted());
                sound(&case, &got);
            }
        }
    }
}

/// A side 5 high over a ledge, with a strip of 1.5. Down to 1.5 of the side, or of the top, the strip keeps its size; with
/// less left beside it the move is refused by the chamfer's name. Volumes by hand: the section times 40.
#[test]
fn a_chamfer_that_no_longer_fits_is_refused_by_name() {
    let b = along_x(&[
        [1.5, 20.0],
        [0.0, 18.5],
        [0.0, 15.0],
        [-5.0, 15.0],
        [-5.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ]);
    let (top, side) = (face_at(&b, TOP), face_at(&b, [20.0, 0.0, 16.0]));
    let cut = 1.125;
    for (pick, far, section) in [
        (top, -2.0, Some(75.0 + 30.0 * 18.0 - cut)),
        (top, -3.4, Some(75.0 + 30.0 * 16.6 - cut)),
        // just as much is left as the setback: the face beside the strip is used up
        (top, -3.5, Some(75.0 + 30.0 * 16.5 - cut)),
        (top, -4.0, None),
        (top, -5.0, None),
        (top, -6.0, None),
        (side, -10.0, Some(75.0 + 10.0 * 15.0 + 20.0 * 20.0 - cut)),
        (side, -28.0, Some(75.0 + 28.0 * 15.0 + 2.0 * 20.0 - cut)),
        (side, -28.5, Some(75.0 + 28.5 * 15.0 + 1.5 * 20.0 - cut)),
        (side, -29.0, None),
        (side, 4.0, Some(15.0 + 34.0 * 20.0 - cut)),
        // level with the side of the ledge, and past it with the groove that leaves
        (side, 5.0, Some(35.0 * 20.0 - cut)),
        (side, 6.0, Some(36.0 * 20.0 - 15.0 - cut)),
    ] {
        for call in CALLS {
            let got = moved(
                &b,
                &[pick],
                Motion::Offset(mm(far)),
                MoveOptions::default(),
                call,
            );
            match (got, section) {
                (Ok((got, _)), Some(section)) => {
                    let want = 40.0 * section;
                    assert!(
                        (vol(&got) - want).abs() < 1e-6,
                        "{far}, {call}: {}",
                        vol(&got)
                    );
                    sound(call, &got);
                }
                (Err(e), None) => assert!(e.contains("ChamferSize"), "{far}, {call}: {e}"),
                // the local move has no step that uses a face up with others moving along
                (Err(e), Some(_)) if call == "local" && [-3.5, -28.5, 5.0, 6.0].contains(&far) => {
                    let named = e.contains(if far < 0.0 {
                        "ChamferSize"
                    } else {
                        "GapDoesNotClose"
                    });
                    assert!(named, "{far}, {call}: {e}");
                }
                (got, _) => panic!("{far}, {call}: {:?}", got.map(|g| vol(&g.0))),
            }
        }
    }
}

/// Both faces of a strip moved at once take it along, 1 out each.
#[test]
fn a_strip_goes_with_both_its_faces() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let picks = [face_at(&b, TOP), face_at(&b, [20.0, 0.0, 9.0])];
    let want = chamfer(
        &block([0.0, -1.0, 0.0], [40.0, 31.0, 21.0]),
        &[[20.0, -1.0, 21.0]],
        1.5,
    );
    let by = Motion::Offset(mm(1.0));
    let way = Motion::Translate(Vec3::new(0.0, -1.0, 1.0));
    for (call, by) in [
        ("local", by),
        ("direct", by),
        ("offset", by),
        ("local", way),
        ("direct", way),
    ] {
        let (got, said) = moved(&b, &picks, by, MoveOptions::default(), call).unwrap();
        assert_eq!(unlike(&got, &want), None, "{call}, {by:?}");
        assert!(said.is_empty(), "{said:?}");
        sound(call, &got);
    }
}

/// A move prepared once and made at several distances keeps the size each time.
#[test]
fn a_prepared_move_keeps_the_size_too() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = face_at(&b, TOP);
    with_cx(|cx| {
        let ready = scx_offset::direct::prepare(&b, &[top], cx).unwrap();
        for (far, want) in [(1.0, 25_155.0), (-1.0, 22_755.0), (3.0, 27_555.0)] {
            let done = ready.apply(Motion::Offset(mm(far)), cx).unwrap();
            assert!(
                (vol(&done.body) - want).abs() < 1e-6,
                "{far}: {}",
                vol(&done.body)
            );
        }
    });
}

/// The look is the move's work, and a stop in it stops the move.
#[test]
fn the_look_is_paid_for_and_stopped() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = face_at(&b, TOP);
    let asks = [(top, Motion::Offset(mm(1.0)))];
    let doc = Document::default();
    let stop = Stop::new();
    let mut scratch = PlainCx::new();
    let used = {
        let cx = scratch.cx_stopping(&doc, &stop);
        let mut budget = scx_num::budget::Budget::unlimited();
        let kept = scx_local::kept_strips(&b, &asks, &mut budget, &cx).unwrap();
        assert_eq!(kept.strips.len(), 1);
        for less in [1, budget.used() / 2, budget.used() - 1] {
            let mut short = scx_num::budget::Budget::new(budget.used() - less);
            let out = scx_local::kept_strips(&b, &asks, &mut short, &cx).unwrap_err();
            assert_eq!(out.kind(), ErrorKind::Exhausted, "{less}");
        }
        budget.used()
    };
    let work = with_cx(|cx| {
        let options = MoveOptions::default();
        let (kept, plain) = (options, options.chamfers(MovedChamfers::KeepPlane));
        let by = Motion::Offset(mm(1.0));
        [kept, plain].map(|o| {
            scx_local::move_faces_with(&b, &[top], by, o, cx)
                .unwrap()
                .report
                .work
        })
    });
    assert!(work[0] >= used, "{work:?}, {used}");
    stop.set();
    let cx = scratch.cx_stopping(&doc, &stop);
    let mut budget = scx_num::budget::Budget::unlimited();
    let out = scx_local::kept_strips(&b, &asks, &mut budget, &cx).unwrap_err();
    assert_eq!(out.kind(), ErrorKind::Cancelled);
}

/// The walls of a box are told by their right angles for a few units each. With walls that lean by a hundredth of a degree they are
/// read, and are no chamfers either.
#[test]
fn a_plain_block_is_told_by_its_right_angles() {
    let look = |b: &Brep, at: [f64; 3]| {
        with_cx(|cx| {
            let mut budget = cx.budget();
            let asks = [(face_at(b, at), Motion::Offset(mm(1.0)))];
            let kept = scx_local::kept_strips(b, &asks, &mut budget, cx).unwrap();
            assert!(kept.strips.is_empty() && kept.stored.is_empty());
            assert!(kept.unclear.is_empty(), "{:?}", kept.unclear);
            budget.used()
        })
    };
    let plain = look(&boxed(0.0), TOP);
    assert!(plain <= 80, "{plain}");
    let lean = 30.0 * fmath::tan(0.01_f64.to_radians());
    let leaning = along_x(&[[0.0, 0.0], [30.0, 0.0], [30.0 - lean, 30.0], [lean, 30.0]]);
    let read = look(&leaning, [20.0, 15.0, 30.0]);
    assert!(read > 4 * plain, "{read}, {plain}");
}

/// A strip square to one of its two faces is a chamfer where the other leans over it: a knife edge of 30 degrees cut 1 from its
/// tip, setbacks 1 and 1.1547. The flat under it goes 1 down, and the cut stays 1 from the new tip, which is `sqrt 3`
/// farther out. By hand: the triangle up to the tip less the cut one, times 40.
#[test]
fn a_strip_square_to_one_face_keeps_its_size_too() {
    let slope = 1.0 / 3.0_f64.sqrt();
    let b = along_x(&[[1.0, 0.0], [30.0, 0.0], [30.0, 30.0 * slope], [1.0, slope]]);
    let under = [face_at(&b, [20.0, 15.0, 0.0])];
    let long = 30.0 + 3.0_f64.sqrt();
    let want = 20.0 * slope * (long * long - 1.0);
    for call in CALLS {
        let by = Motion::Offset(mm(1.0));
        let (got, said) = moved(&b, &under, by, MoveOptions::default(), call).unwrap();
        assert!((vol(&got) - want).abs() < 1e-6, "{call}: {}", vol(&got));
        assert!(said.is_empty(), "{call}: {said:?}");
        sound(call, &got);
    }
}

/// The look and the move are on one grant, in each call: what the report says is what was spent, a grant one short of it ends the
/// move, and so does one that the look alone uses up.
#[test]
fn the_look_and_the_move_share_one_grant() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let top = [face_at(&b, TOP)];
    let asks = [(top[0], Motion::Offset(mm(1.0)))];
    let look = with_cx(|cx| {
        let mut budget = cx.budget();
        scx_local::kept_strips(&b, &asks, &mut budget, cx).unwrap();
        budget.used()
    });
    for call in CALLS {
        let run = |grant: u64| {
            let doc = Document::default();
            let mut own = PlainCx::with_budget(grant);
            let cx = &mut own.cx(&doc);
            let by = Motion::Offset(mm(1.0));
            let made = match call {
                "local" => scx_local::move_faces(&b, &top, by, cx)
                    .map(|m| m.report.work)
                    .map_err(|e| e.kind()),
                "direct" => scx_offset::direct::move_faces(&b, &top, by, cx)
                    .map(|m| m.report.work)
                    .map_err(|e| e.kind()),
                _ => scx_offset::offset_faces(&b, &[(top[0], mm(1.0))], Join::Extend, cx)
                    .map(|m| m.report.work)
                    .map_err(|e| e.kind()),
            };
            (made, own.charged())
        };
        let (made, spent) = run(1 << 40);
        let whole = made.unwrap();
        assert!(
            whole > look && spent >= look,
            "{call}: {whole}, {spent}, {look}"
        );
        // (a step may set aside more than it spends)
        assert_eq!(run(whole + 1000).0, Ok(whole), "{call}");
        for grant in [1, look / 2, look, look + 1, whole - 1] {
            let e = run(grant).0.unwrap_err();
            assert_eq!(e, ErrorKind::Exhausted, "{call}: {grant} of {whole}");
        }
    }
}

/// A pocket that the top passes stays as the post it leaves without the choice, and the strip keeps its size.
#[test]
fn a_strip_keeps_its_size_where_the_face_passes_a_pocket() {
    let b = chamfer(&boxed(0.0), &[[20.0, 0.0, 20.0]], 1.5);
    let b = cut(&b, &block([10.0, 20.0, 17.0], [4.0, 4.0, 60.0]));
    let top = face_at(&b, TOP);
    for call in ["direct", "offset"] {
        let by = Motion::Offset(mm(-4.0));
        let (got, said) = moved(&b, &[top], by, MoveOptions::default(), call).unwrap();
        // 40 x 30 x 16, the strip of 1.5 off it and the post of 4 x 4 x 1 on it
        assert!((vol(&got) - 19171.0).abs() < 1e-6, "{call}: {}", vol(&got));
        assert!(
            matches!(said.as_slice(), [w] if matches!(w.kind, WarningKind::LeftStanding { .. })),
            "{said:?}"
        );
        sound(call, &got);
    }
}
