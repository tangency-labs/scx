// Written for solidcorex. Apache-2.0.
//! The joint of two cylinders of one radius rounded and chamfered (row `PF5739`, from the case
//! lab's pin sweep, bucket A of `two_cylinders`): cylinder A, radius 1 and length 6 along x
//! about the origin, united with cylinder B of the same radius from the origin, leaning from
//! x toward z (90: square to A), and ending 2 past A's wall. Their walls are tangent at
//! (0, +-1, 0), where the joint's two branches meet: each branch's round or chamfer runs to
//! zero there (a vanishing end), and the two blends of a vertex meet only at that point.
//!
//! scx refused every one (`blend_via_setback`: the rounds' rails at the vertex were not proved
//! apart, as each rail turns round the cylinders and meets the other again at the other
//! tangent vertex); the span-by-span rails-apart read of row PF5982 builds them. The pin
//! builds each as a valid body.
//!
//! Both kernels fit the blend faces to the approximation tolerance (half the zone, the pin's
//! `approx_tol3d`). The scale the volumes are compared at, in both modes, is the blend faces'
//! area times twice that (the section tolerance), plus an allowance for each volume's own
//! integration: a first-order estimate of what two such fits differ by, not a certified bound
//! on the volume's error.
//!
//! Rounds: the pin's volumes (its body checks valid, `Body::check(All)`; no closed form for a
//! round of a joint whose angle varies along it). Chamfers: scx's chamfer of a chain whose
//! wedge varies holds one ball radius `r = d tan(w/2)` at the wedge `w` its run is read at
//! (90 degrees at lean 90), so its setbacks are `r cot` of the station's half wedge; the pin
//! holds the setback `d` at every station (pin #34846, row `PF5758`), which is the truth
//! under D50 b (a chamfer held a distance `d` from the edge, measured along each face, D59).
//! At lean 90 the joint is the two branches `(+-sin t, cos t, sin t)`, `t` in `[0, pi]`, the
//! angle `psi` between the walls' normals has `cos psi = cos^2 t`, and the speed is
//! `sqrt(1 + cos^2 t)`: the held setback adds `d^2/2 sin psi` a unit length, `(8/3) d^2` in
//! all (over the two branches `d^2 sin t (1 + cos^2 t)`, `t` in `[0, pi]`), and scx's held
//! radius `d^2/2 sin psi tan^2(psi/2)`, which is `d^2/2 sin^3 t` a unit of `t`, `(4/3) d^2` in
//! all. The union itself is `9 pi - 8/3` there: `6 pi` and `3 pi`, less the half of two
//! crossed unit cylinders' common part (`16/3`) that B takes, so the pin's lean 90 volumes are
//! checked against `9 pi - 8/3 + (8/3) d^2` with no blend built.
//! (That sum leaves out the narrowing by the tangent vertices, where a foot would pass the
//! touch: [`HELD`] is the integral with it.)
//!
//! Two equal chamfers there run into each other along a wall and meet in an edge on its ruling
//! (rows `PF7293`, `PF8082`): `tangent_cylinder_walls_chamfer_holds_its_setback` holds what the two
//! add, one branch's chamfer alone is held to its share.
//!
//! Counts: scx carries one blend face along each whole branch, across B's seam vertex at
//! (1, 0, 1), so 7 faces, 14 edges and 5 vertices where the pin has one face per edge (8, 13,
//! 7): the same shape, represented with fewer faces.
//!
//! The Full check: clean under Sample (what SolidCraft runs). Under Prove it leaves one pair
//! undecided, the two blends at a tangent vertex: both vanish there and are tangent to each
//! other and to both walls, so the certified intersector meets their touch at the vertex and
//! refuses it (`Unresolved`, the vertex within the refused box's size of its middle), and the
//! corner's ball is not proved for a face whose chart is singular there (scx-check `corner`,
//! "A face vanishing at the vertex"; the vanishing run of row PF5286 reads a face against its
//! own supports only, and neither blend supports the other). The pin's check samples and
//! passes it. Under Prove at most that one undecided pair is accepted, and nothing else; none
//! passes too, for when the checker reads it (row `PF6379`, a Prove reading of two faces
//! vanishing at one vertex). The reproducer is each of [`ROUNDS`] under Prove; the pair is the
//! round of the branch through (1, 0, 1), at lean 90, and that of the branch through
//! (-1, 0, 1), and the point left is by the tangent vertex (0, 1, 0).
//!
//! One chamfer leaves another pair instead (row `PF8082`): 0.1 at lean 60 under Prove, the chamfer
//! narrowing into (0, 1, 0) and B's wall, which it is on. The wall ends 0.115 up its ruling from
//! that vertex, where the second chamfer takes over the edge, and the point left lies between, off
//! the wall: the two surfaces are tangent on along the ruling past the wall's end.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{chamfer_ask, cylinder, round_ask, sides_ask, vol};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The union of A and B at `lean` degrees, B of A's radius (the case's `rb = RA`).
fn joint(lean: f64) -> Brep {
    joint_cut(lean, Proofs::default())
}

/// [`joint`] with the union taken under `proofs`.
fn joint_cut(lean: f64, proofs: Proofs) -> Brep {
    let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let a = cylinder([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 6.0);
    let b = cylinder([0.0, 0.0, 0.0], [c, 0.0, s], 1.0, 1.0 / s + 2.0);
    with_proofs(proofs, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edges between A's wall and B's wall: those whose two faces are different cylinders.
fn joint_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let wall = |f: &FaceId| {
                matches!(
                    b.face(*f).map(scx_brep::Face::surface),
                    Some(Surface::Cylinder(_))
                )
            };
            matches!(faces.as_slice(), [f, g] if f != g && wall(f) && wall(g))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The rounds of bucket A: lean, radius, and the pin's volume.
const ROUNDS: [(f64, f64, f64); 4] = [
    (90.0, 0.05, 25.609_015_321_504_494),
    (90.0, 0.1, 25.613_043_910_894),
    (60.0, 0.05, 25.683_338_744_311_506),
    (60.0, 0.1, 25.689_889_547_380_524),
];

/// What a chamfer held `d` along both walls adds on each branch: lean, `d`, the branch on the
/// side `x > 0` and the one on `x < 0`. The section's area moved along the edge, integrated over
/// the branch with the narrowing by its ends; no kernel's volume.
const HELD: [(f64, f64, [f64; 2]); 4] = [
    (90.0, 0.05, [0.003_313_313, 0.003_313_313]),
    (90.0, 0.1, [0.013_175_081, 0.013_175_081]),
    (60.0, 0.05, [0.004_258_518, 0.002_401_864]),
    (60.0, 0.1, [0.016_755_649, 0.009_592_666]),
];

/// A blended body: its volume and the scale it is compared at (module docs).
struct Blended {
    volume: f64,
    allowance: f64,
}

/// `ask` on the joint at `lean` under `proofs`: built, a solid with no finding under the Full
/// check, nothing undecided under Sample and under Prove at most one touch at a tangent vertex:
/// the two blends' (row PF6379, module docs), or, for a chamfer at lean 60 alone, that of a chamfer
/// narrowing into the vertex and the wall it is on, which ends short of the vertex (0.1: row
/// PF8082, module docs; 0.05: row PF9527, a proof lost by row PF9401, which made the far branch's
/// whole piece one face).
/// Of scx's counts; its volume, more than the joint's, and allowance (module docs).
fn blended(
    lean: f64,
    ask: &BlendAsk,
    proofs: Proofs,
    want: (usize, usize, usize),
    what: &str,
) -> Blended {
    let body = joint(lean);
    let out = with_proofs(proofs, |cx| {
        scx_blend::blend_with(
            &body,
            core::slice::from_ref(ask),
            &BlendOptions::default(),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{what}: {e}"))
    .done
    .body;
    let found = with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    let made = |f: FaceId| body.face(f).is_none();
    let tangent = [1.0, -1.0].map(|y| Point3::new(0.0, y, 0.0));
    let at_vertex = |at: Point3, size: f64| tangent.iter().any(|&v| at.distance(v) <= size);
    let narrowed = lean == 60.0
        && ask.section == Section::Chord
        && matches!(ask.size, Size::Chamfer(Chamfer::Equal(d)) if d.mm() == 0.1 || d.mm() == 0.05);
    // `f` has the tangent vertex `at` is by for a vertex
    let comes_to = |f: FaceId, at: Point3, size: f64| {
        let face = out.face(f).unwrap();
        face.uses()
            .flat_map(|u| [u.edge().start().point(), u.edge().end().point()])
            .any(|p| {
                let near = |v: &&Point3| p.distance(**v) <= out.resolution().zone().mm();
                tangent
                    .iter()
                    .find(near)
                    .is_some_and(|&v| at.distance(v) <= size)
            })
    };
    let share_an_edge = |f: FaceId, g: FaceId| {
        out.edges()
            .any(|e| [f, g].iter().all(|&x| e.fins().any(|fin| fin.face == x)))
    };
    let chamfer_and_wall = |a: FaceId, b: FaceId, at: Point3, size: f64| {
        let [new, old] = if made(a) { [a, b] } else { [b, a] };
        let wall = matches!(out.face(old).unwrap().surface(), Surface::Cylinder(_));
        narrowed
            && made(new)
            && !made(old)
            && wall
            && comes_to(new, at, size)
            && !comes_to(old, at, size)
            && share_an_edge(new, old)
    };
    assert!(found.undecided.len() <= 1, "{what}: {:?}", found.undecided);
    for u in &found.undecided {
        let touch = proofs == Proofs::Prove
            && matches!(u, Undecided::SsiRefused { a, b, cause: SsiError::Unresolved { at, size } }
                if a != b
                    && at_vertex(*at, size.mm())
                    && (made(*a) && made(*b) || chamfer_and_wall(*a, *b, *at, size.mm())));
        assert!(touch, "{what}: {u:?}");
    }
    assert_eq!(found.class, Class::Solid, "{what}");
    let counts = (
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    );
    assert_eq!(counts, want, "{what}");
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let blend_area: f64 = out
        .faces()
        .filter(|f| body.face(f.id()).is_none())
        .map(|f| {
            face_area(
                f,
                accuracy,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let volume = vol(&out);
    assert!(volume > vol(&body), "{what}: {volume}");
    // a comparison scale: each side's fit at its approximation tolerance over the blend faces,
    // and each volume's integration to 1e-12
    let fits = blend_area * out.resolution().xsect().mm();
    Blended {
        volume,
        allowance: fits + 2e-12 * volume,
    }
}

/// Each round builds under Sample and Prove, with no finding, at the pin's volume; under Prove
/// the check may leave the one pair of PF6379 undecided ([`blended`]).
#[test]
fn tangent_cylinder_walls_round_to_the_tangent_points() {
    for (lean, r, pin) in ROUNDS {
        let ask = round_ask(joint_edges(&joint(lean)), r);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("lean {lean} round {r} {proofs:?}");
            let b = blended(lean, &ask, proofs, (7, 14, 5), &what);
            assert!(
                (b.volume - pin).abs() <= b.allowance,
                "{what}: {} against the pin's {pin} (allowance {})",
                b.volume,
                b.allowance
            );
        }
    }
}

/// What two equal chamfers of 0.1 add at each lean and its supplement: the integral of [`HELD`]
/// over both branches, no kernel's volume. At lean 30 the far branch would reach `x = cot 15`, 3.73,
/// past A's end at 3: there it is integrated by slices `y = const`, each kept to `x <= 3` (the
/// same slices uncut give the other four, and 0.031382 for the branch run on, to 4e-7).
const MEET: [(f64, f64); 5] = [
    (30.0, 0.022_788_21),
    (45.0, 0.027_250_483),
    (60.0, 0.026_348_316),
    (75.0, 0.026_301_375),
    (90.0, 0.026_350_163),
];

/// Row `PF7293`: two equal chamfers of the joint's two branches run into each other along B's and
/// A's rulings through each tangent vertex and meet in an edge there, at every lean and however
/// the joint was cut. Each was built up to 65 percent short before (row `PF1992`: one ball radius
/// over the varying wedge; at 0.1 and lean 90 it added 0.013333 where the held distance adds
/// 0.026350), then refused.
#[test]
fn two_equal_chamfers_into_a_tangent_end_meet_along_a_wall() {
    let mut failed = Vec::new();
    for (lean, want) in MEET.iter().flat_map(|&(l, w)| [(l, w), (180.0 - l, w)]) {
        for cut in [Proofs::Sample, Proofs::Prove] {
            let body = joint_cut(lean, cut);
            let ask = chamfer_ask(joint_edges(&body), 0.1);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("lean {lean} cut {cut:?} {proofs:?}");
                match with_proofs(proofs, |cx| {
                    scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                }) {
                    Ok(b) => {
                        let added = vol(&b.done.body) - vol(&body);
                        // the chamfers' faces, under 0.2 wide and 10 long, off by the zone
                        if (added - want).abs() > 2e-5 {
                            failed.push(format!("{what}: adds {added}, not {want}"));
                        }
                    }
                    Err(e) => failed.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// One branch chamfered alone has no other chamfer to run into: it is not refused by that name
/// (row `PF7293`), and it adds what the held distance adds on that branch ([`HELD`]).
///
/// One rail runs along a wall's own seam from the tangent point and leaves it where the chamfer
/// starts to narrow, a corner of the rail: the edge is cut there, so no fit runs over it and swings
/// past the seam.
#[test]
fn one_chamfer_alone_into_a_tangent_end_builds() {
    let mut failed = Vec::new();
    for (lean, d, held) in HELD {
        let body = joint(lean);
        for (branch, want) in branches(&body).into_iter().zip(held) {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("lean {lean} d {d} branch {branch:?} {proofs:?}");
                let ask = chamfer_ask(branch.clone(), d);
                let got = with_proofs(proofs, |cx| {
                    scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                });
                match got {
                    Ok(b) => {
                        let out = b.done.body;
                        let check =
                            with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full))
                                .unwrap();
                        // the chamfer's face, under 0.2 wide and 5 long, off by the zone
                        let added = vol(&out) - vol(&body);
                        if (added - want).abs() > 5.0 * 2.0 * d * 1e-5 {
                            failed.push(format!("{what}: adds {added}, held {want}"));
                        }
                        if check.class != Class::Solid || !check.list.is_empty() {
                            failed.push(format!("{what}: {:?} {:?}", check.class, check.list));
                        }
                        // the lengths along the faces are measured, and the body says so in
                        // every mode, whatever else its faces' own records hold
                        let along = Basis::Sampled {
                            owed: Owed::ChamferAlong,
                        };
                        if !out.noted().contains(&along) {
                            failed.push(format!("{what}: notes {:?}", out.noted()));
                        }
                    }
                    Err(e) => failed.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF7394`: one of a branch's two edges asked alone runs on over B's seam to the branch's other
/// tangent end, and is cut where it starts to narrow at both. The end of the rest was not read
/// where the trace of it alone ran on along the ellipse to the first tangent point: the chamfer's
/// face kept the corner of its rails (two `Kink`s), or a rail over it met a wall's seam undecided.
/// At lean 120, 0.05, both edges asked kept it too.
///
/// What each adds is [`HELD`]'s integral on the branch `x > 0` at these sizes, no kernel's volume.
#[test]
fn one_edge_of_a_branch_is_chamfered_to_both_tangent_ends() {
    let mut failed = Vec::new();
    for (lean, d, want) in [
        (45.0, 0.05, 0.005_072_299),
        (45.0, 0.2, 0.075_285_364),
        (120.0, 0.05, 0.002_401_865),
    ] {
        let body = joint(lean);
        let [near, _] = branches(&body);
        assert_eq!(near.len(), 2, "lean {lean}: B's seam cuts the branch");
        // the branch's two edges mirror each other in y
        for edges in [vec![near[0]], near.clone()] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("lean {lean} d {d} {edges:?} {proofs:?}");
                let ask = chamfer_ask(edges.clone(), d);
                let got = with_proofs(proofs, |cx| {
                    scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                });
                let out = match got {
                    Ok(b) => b.done.body,
                    Err(e) => {
                        failed.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                let check =
                    with_proofs(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                if check.class != Class::Solid || !check.list.is_empty() {
                    failed.push(format!("{what}: {:?} {:?}", check.class, check.list));
                }
                // the chamfer's face, under 2 d wide and 5 long, off by the zone
                let added = vol(&out) - vol(&body);
                if (added - want).abs() > 5.0 * 2.0 * d * 1e-5 {
                    failed.push(format!("{what}: adds {added}, held {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The point at the middle of `e`'s interval.
fn middle(b: &Brep, e: EdgeId) -> Point3 {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => panic!("{e:?} has no curve"),
    }
}

/// The joint's two branches, by the side of the tangent points their edges' middles lie on.
fn branches(b: &Brep) -> [Vec<EdgeId>; 2] {
    joint_edges(b)
        .into_iter()
        .partition::<Vec<_>, _>(|&e| middle(b, e).x > 0.0)
        .into()
}

/// The truth (D50 b): each chamfer holds its setback `d` along both walls at every station,
/// and the two add what the branches do ([`HELD`]): they meet in an edge along the
/// walls' rulings through each tangent vertex.
#[test]
fn tangent_cylinder_walls_chamfer_holds_its_setback() {
    for (lean, d, held) in HELD {
        let body = joint(lean);
        let want = vol(&body) + held[0] + held[1];
        let ask = chamfer_ask(joint_edges(&body), d);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("lean {lean} chamfer {d} {proofs:?}");
            // each branch's chamfer in three: whole between, narrowing into either touch. At lean 90
            // the two of a touch are alike and their shared edge ends both narrowings. The whole piece
            // is one face at every size: at lean 60, 0.05, where its cuts lie within two degrees of
            // the touches, the far branch's was in two, parted at B's seam vertex (row PF9401)
            let counts = if lean == 90.0 {
                (11, 24, 11)
            } else {
                (11, 26, 13)
            };
            let b = blended(lean, &ask, proofs, counts, &what);
            assert!(
                (b.volume - want).abs() <= b.allowance,
                "{what}: {} against the held setback's {want} (allowance {})",
                b.volume,
                b.allowance
            );
        }
    }
}

/// The joint's crease closes at both tangent vertices, where the proof that a held chamfer's
/// wedge does not turn over along its edge (row `PF6216`) has no sign to read: whatever the lean,
/// however the joint was cut and whichever side's distance is the longer, none is refused as
/// leaving its wedge. Two equal ones build (row `PF7293`); a chamfer that builds adds to the joint.
#[test]
fn a_chamfer_into_closing_tangent_ends_is_not_refused_as_leaving_its_wedge() {
    let mut refused = Vec::new();
    for lean in [30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0] {
        for cut in [Proofs::Sample, Proofs::Prove] {
            let body = joint_cut(lean, cut);
            let edges = joint_edges(&body);
            assert!(edges.len() >= 2, "lean {lean} cut under {cut:?}: {edges:?}");
            let along = body.edge(edges[0]).unwrap().fins().next().unwrap().face;
            for (d1, d2) in [(0.1, 0.1), (0.1, 0.05), (0.05, 0.1)] {
                let ask = sides_ask(edges.clone(), d1, d2, along);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("lean {lean} cut {cut:?}, {d1} by {d2} {proofs:?}");
                    let got = with_proofs(proofs, |cx| {
                        scx_blend::blend(&body, core::slice::from_ref(&ask), cx)
                    });
                    match got {
                        Ok(b) => assert!(vol(&b.done.body) > vol(&body), "{what}"),
                        Err(e) if d1 == d2 || format!("{e:?}").contains("LeavesWedge") => {
                            refused.push(format!("{what}: {e:?}"));
                        }
                        Err(_) => {}
                    }
                }
            }
        }
    }
    assert!(
        refused.is_empty(),
        "{} refused:\n{}",
        refused.len(),
        refused.join("\n")
    );
}

/// Row `PF9016`: where a held chamfer starts to narrow into a tangent end is read off its edge
/// traced alone, and that trace stops at the edge's own ends. Run on past them, at lean 150, held
/// 0.1 along B's wall and 0.05 along A's, two traces went over the next edge up to its tangent
/// vertex by 21135 and 25048 spans, and the blend took over 262144 units of work; it takes under
/// 16384. What the chamfer adds is each section's area moved along the edge, narrowed by the
/// vertices and cut off at A's cap, which the sharp branch runs out through, integrated without a
/// kernel (it gives [`HELD`] at leans 90 and 60; the distances the other way round add 0.0115313).
#[test]
fn where_a_chamfer_starts_to_narrow_is_read_without_tracing_past_its_edge() {
    let body = joint_cut(150.0, Proofs::Sample);
    let edges = joint_edges(&body);
    let along = body.edge(edges[0]).unwrap().fins().next().unwrap().face;
    let ask = sides_ask(edges, 0.1, 0.05, along);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs).with_budget(65_536);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = scx_blend::blend(&body, core::slice::from_ref(&ask), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
            .done
            .body;
        let added = vol(&out) - vol(&body);
        assert!((added - 0.011_560_5).abs() < 1e-5, "{proofs:?}: {added}");
    }
}
