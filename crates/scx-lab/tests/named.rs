// Written for solidcorex. Apache-2.0.
//! What a failed node's kernel error names (row `PF5779`): the entities of its inputs the
//! viewer marks, each in the input whose body holds it. One small case per kind of failure:
//! a round and a chamfer too large for the step they run along, and a subtraction leaving a
//! slab, and a wide bore leaving a wall, thinner than the resolution; and a blend refused at a
//! corner. A narrower bore's walls are left out, and the result says so.

use scx_brep::op::Removal;
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_lab::run::{Mode, NotMade, blend_targets, run_mode_body, shown_body};
use scx_lab::{Point, load};

/// A 2 x 2 x 1 block `a` with a 1 x 1 x 1 block `b` standing on the middle of its top (0.5
/// of `a`'s top showing round `b`), united; then `op` of the joint between them at `size`. Where
/// `notched`, `a` has a notch 0.3 wide in a corner.
fn step(op: &str, size: f64, notched: bool) -> String {
    let corner = if notched {
        "[2.0, 1.7], [1.7, 1.7], [1.7, 2.0]"
    } else {
        "[2.0, 2.0]"
    };
    format!(
        "describe(\"step\", \"a box on a box, the joint blended\");\n\
         let a = tapered(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),\n\
             polygon([[0.0, 0.0], [2.0, 0.0], {corner}, [0.0, 2.0]]), 1.0, 0.0);\n\
         let b = box(frame([0.5, 0.5, 1.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
         let u = union(a, b);\n\
         show({op}(u, between(a, b), {size:?}));"
    )
}

/// The first shape not made of `source` in each mode, and the case.
fn failed(source: &str) -> (scx_lab::case::Case, Vec<(Mode, NotMade)>) {
    let case = load(source, &Point::new()).unwrap_or_else(|e| panic!("{}", e.message));
    let fails = Mode::BOTH
        .iter()
        .map(|&m| {
            let e = shown_body(&case, m).map(|_| ()).unwrap_err();
            (m, e)
        })
        .collect();
    (case, fails)
}

/// The body of node `n` of `case` under `mode`.
fn body_of(case: &scx_lab::case::Case, n: usize, mode: Mode) -> Brep {
    let mut c = case.clone();
    c.show = Some(n);
    c.expects.clear();
    shown_body(&c, mode).unwrap_or_else(|e| panic!("{e:?}"))
}

/// The faces on either side of `edge` in `body`.
fn faces_of(body: &Brep, edge: EdgeId) -> Vec<FaceId> {
    body.edges()
        .find(|e| e.id() == edge)
        .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
}

/// The extreme coordinates `axis` of `face`'s vertices in `body`: (least, greatest).
fn span(body: &Brep, face: FaceId, axis: usize) -> (f64, f64) {
    let mut out = (f64::INFINITY, f64::NEG_INFINITY);
    for e in body.edges() {
        if !e.fins().any(|f| f.face == face) {
            continue;
        }
        for p in [e.start().point(), e.end().point()] {
            let x = [p.x, p.y, p.z][axis];
            out = (out.0.min(x), out.1.max(x));
        }
    }
    out
}

/// A round or chamfer too large for the step: refused, naming the edge of the ask that
/// limits and the face its rail runs off, both in the blend's input (the union, node 2):
/// one of the edges the blend took, and one of that edge's two faces. The step's top shows 0.5
/// round the upper block, so a round of 0.9 is too large as 3 is (row PF6362). A chamfer of 0.9
/// is cut by the sides of a whole step ([`a_chamfer_past_the_step_is_cut_by_its_sides`]) but not
/// where the step turns in; its refusal names no size.
#[test]
fn a_blend_too_large_names_an_edge_it_took_and_the_face_it_runs_off() {
    for (op, size, notched, name) in [
        ("round", 3.0, false, "blend_too_large"),
        ("round", 0.9, false, "blend_too_large"),
        ("chamfer", 0.9, true, "blend_unrolled"),
    ] {
        let (case, fails) = failed(&step(op, size, notched));
        for (mode, e) in fails {
            let tag = format!("{op} {size} {mode:?}: {e:?}");
            assert_eq!((e.node, e.name.as_str()), (3, name), "{tag}");
            let (input, took) = blend_targets(&case, 3, mode).unwrap_or_else(|x| panic!("{x:?}"));
            assert_eq!(took.len(), 4, "{tag}: the joint's four edges");
            let [(2, Entity::Edge(edge)), (2, Entity::Face(face))] = e.entities.as_slice() else {
                panic!("{tag}: not an edge and a face of the input");
            };
            assert!(took.contains(edge), "{tag}: {edge} not taken");
            assert!(
                faces_of(&input, *edge).contains(face),
                "{tag}: {face} off {edge}"
            );
        }
    }
}

/// A chamfer of 0.9 round the upper block, 0.5 of the step showing: built, cut by the step's four
/// sides carried on up (row PF10771). It adds 3 x 0.4 up to where it comes in from the sides, and
/// above that the integral of (1 + 2 u)^2 - 1 over u from 0 to 0.5, which is 2/3.
#[test]
fn a_chamfer_past_the_step_is_cut_by_its_sides() {
    let case = load(&step("chamfer", 0.9, false), &Point::new())
        .unwrap_or_else(|e| panic!("{}", e.message));
    for mode in Mode::BOTH {
        let (m, _) = run_mode_body(&case, mode);
        let (got, _) = m.volume.unwrap_or_else(|| panic!("{mode:?}: {m:?}"));
        let want = 5.0 + 1.2 + 2.0 / 3.0;
        assert!((got - want).abs() < 1e-9, "{mode:?}: {got} for {want}");
    }
}

/// `a` less a block `b` that covers all of it but a slab 1e-5 thick (the resolution, which no
/// body of that resolution holds): refused `ThinnerThanResolution`, naming the two faces that
/// bound the slab, `a`'s at x = 0 (node 0) and `b`'s at x = 1e-5 (node 1), each in its own
/// operand.
#[test]
fn a_boolean_thinner_than_the_resolution_names_each_operands_face() {
    let (case, fails) = failed(
        "describe(\"slab\", \"a block less all of it but a slab at the resolution\");\n\
         let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
         let b = box(frame([0.00001, -1.0, -1.0], [0.0, 0.0, 1.0]), 2.0, 3.0, 3.0);\n\
         show(subtract(a, b));",
    );
    for (mode, e) in fails {
        let tag = format!("{mode:?}: {e:?}");
        assert_eq!(
            (e.node, e.name.as_str()),
            (2, "thinner_than_resolution"),
            "{tag}"
        );
        let [(0, Entity::Face(fa)), (1, Entity::Face(fb))] = e.entities.as_slice() else {
            panic!("{tag}: not a face of a, then one of b");
        };
        // each face lies in its plane x = const: a's at 0, b's at 1e-5
        for (n, f, x) in [(0, *fa, 0.0), (1, *fb, 1e-5)] {
            let (lo, hi) = span(&body_of(&case, n, mode), f, 0);
            assert!(
                (lo - x).abs() < 1e-12 && (hi - x).abs() < 1e-12,
                "{tag}: node {n} {f} spans x {lo}..{hi}"
            );
        }
    }
}

/// A block 2 high whose sides stand `r` from the axis, less a bore 2e-6 short of them.
fn bored(r: f64) -> String {
    format!(
        "describe(\"wall\", \"a block bored to walls under the resolution\");\n\
         let a = box(frame([{:?}, {:?}, 0.0], [0.0, 0.0, 1.0]), {:?}, {:?}, 2.0);\n\
         let b = cylinder(frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]), {:?}, 4.0);\n\
         show(subtract(a, b));",
        -r,
        -r,
        2.0 * r,
        2.0 * r,
        r - 2e-6
    )
}

/// The wall left at each side of [`bored`]`(1)` is 2e-6 thin at the middle and reaches the
/// resolution `z` a half width `w` from it, `w^2 = (1 - 2e-6)^2 - (1 - z)^2`: each is proved
/// thinner than the resolution (row PF7222) and left out, so the four corner posts stand, and
/// the result says so: four pieces opened, each `2 w` by 2 on its side. By hand the cut leaves
/// `2 (4 - pi (1 - 2e-6)^2)` and the four strips 2.9867e-7 of it.
#[test]
fn a_bore_leaving_walls_under_the_resolution_leaves_the_posts_and_names_what_went() {
    let case = load(&bored(1.0), &Point::new()).unwrap_or_else(|e| panic!("{}", e.message));
    let (r, z) = (1.0 - 2e-6_f64, 1e-5);
    let half = ((r - 1.0 + z) * (r + 1.0 - z)).sqrt();
    // The most two faces read as one stand apart: the resolution and the rounding of copies as far
    // out as the bore's end, z = 3 (PF7541).
    let reach = z + scx_num::tol::rounding_of_copies(3.0).mm();
    let left = 2.0 * (4.0 - core::f64::consts::PI * r * r) - 2.9867e-7;
    for mode in Mode::BOTH {
        let (report, body) = run_mode_body(&case, mode);
        let tag = format!("{mode:?}: {report:?}");
        let body = body.unwrap_or_else(|| panic!("{tag}"));
        assert!(report.findings.is_empty() && report.undecided == 0, "{tag}");
        assert_eq!(report.warnings, ["FeatureRemoved"], "{tag}");
        let (volume, _) = report.volume.unwrap_or_else(|| panic!("{tag}"));
        assert!((volume - left).abs() < 1e-9, "{tag}: not {left}");
        assert_eq!(body.regions().filter(|g| g.is_solid()).count(), 4, "{tag}");
        assert_eq!(body.removed().len(), 4, "{tag}: {:?}", body.removed());
        for gone in body.removed() {
            assert_eq!(gone.how, Removal::Opened, "{tag}: {gone:?}");
            let area = 4.0 * half;
            assert!(
                (gone.area - area).abs() < 1e-6 * area,
                "{tag}: {gone:?}, {area}"
            );
            assert!(
                (gone.bound - gone.area * reach).abs() < 1e-14 * gone.bound,
                "{tag}: {gone:?}"
            );
        }
    }
}

/// The same wall in a bore of radius 200, whose strip is nearer the resolution at its ends
/// than the bound's own rounding (docs/88 PF7222: proved to a radius between 120 and 150): it
/// is refused, naming a side of the block (node 0, a plane 200 from the axis) and the bore's
/// wall (node 1, its cylinder).
#[test]
fn a_wide_bore_leaving_a_wall_under_the_resolution_names_the_side_and_the_bore() {
    let (case, fails) = failed(&bored(200.0));
    for (mode, e) in fails {
        let tag = format!("{mode:?}: {e:?}");
        assert_eq!(
            (e.node, e.name.as_str()),
            (2, "thinner_than_resolution"),
            "{tag}"
        );
        let [(0, Entity::Face(side)), (1, Entity::Face(bore))] = e.entities.as_slice() else {
            panic!("{tag}: not a face of the block, then one of the bore");
        };
        let block = body_of(&case, 0, mode);
        let (x, y) = (span(&block, *side, 0), span(&block, *side, 1));
        let flat = |s: (f64, f64)| s.0 == s.1 && (s.0.abs() - 200.0).abs() < 1e-9;
        assert!(flat(x) != flat(y), "{tag}: {side} spans x {x:?}, y {y:?}");
        let tube = body_of(&case, 1, mode);
        let kind = tube
            .face(*bore)
            .map(|f| scx_lab::run::surface_kind(f.surface()));
        assert_eq!(kind, Some("cylinder"), "{tag}");
    }
}

/// A blend refused names what it is refused at. All the cut curves of a torus less a box
/// (`torus_box_corner`) at half 17 and r 0.5 are past the largest size whose rounds meet beside
/// the upright between them, `(25 - r) / sqrt 2 - r` = 16.824, so no ball stands there: the round
/// names that corner first, a vertex of the input (node 4) that ends one of the edges the blend
/// took. Two cylinders crossing at a lean of 15 degrees (`two_cylinders`), rb 0.25: the chamfer of
/// 0.4 is too large, naming one of those edges: at the
/// joint's blunt end the rim, bending round the wall it lies on, curves at `(4 - cos 15) / sin 15 * cos 15 - sin 15` = 11.06 towards
/// the way the leaning wall runs, so sections holding a foot more than 1 / 11.06 = 0.0904 along
/// that wall cross each other (row PF1992).
#[test]
fn a_blend_refused_names_the_corner_or_the_edge_it_took() {
    let num = scx_lab::case::Value::Num;
    let text = |s: &str| scx_lab::case::Value::Text(s.into());
    let torus = include_str!("../cases/torus_box_corner.rhai");
    let lean = include_str!("../cases/two_cylinders.rhai");
    for (blend, source, params, node, name) in [
        (
            "round",
            torus,
            vec![
                ("half", num(17.0)),
                ("r", num(0.5)),
                ("edges", text("curves")),
            ],
            5,
            "blend_mitre",
        ),
        (
            "chamfer",
            lean,
            vec![
                ("rb", num(0.25)),
                ("lean", num(15.0)),
                ("size", num(0.4)),
                ("blend", text("chamfer")),
            ],
            3,
            "blend_too_large",
        ),
    ] {
        let point: Point = params
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect();
        let case = load(source, &point).unwrap_or_else(|e| panic!("{}", e.message));
        let e = shown_body(&case, Mode::Sample).map(|_| ()).unwrap_err();
        let tag = format!("{blend}: {e:?}");
        assert_eq!((e.node, e.name.as_str()), (node, name), "{tag}");
        let (input, took) =
            blend_targets(&case, node, Mode::Sample).unwrap_or_else(|x| panic!("{x:?}"));
        if blend == "chamfer" {
            let [(2, Entity::Edge(edge))] = e.entities.as_slice() else {
                panic!("{tag}: not one edge of the input");
            };
            assert!(took.contains(edge), "{tag}: {edge} not taken");
            continue;
        }
        let [(4, Entity::Vertex(v)), ..] = e.entities.as_slice() else {
            panic!("{tag}: no vertex of the input first");
        };
        assert!(
            input
                .edges()
                .filter(|x| took.contains(&x.id()))
                .any(|x| x.start().id() == *v || x.end().id() == *v),
            "{tag}: {v} ends no edge taken"
        );
    }
}

/// The leaning cylinders' joint at 17 degrees and rb 0.49, rounded 0.01: refused at a corner of the
/// joint until the mitre's march left its side point into the band between the rails (row PF11522).
/// The round builds and checks clean.
#[test]
fn a_small_round_on_a_leaning_joint_builds() {
    let num = scx_lab::case::Value::Num;
    let point: Point = [
        ("rb", num(0.49)),
        ("lean", num(17.0)),
        ("size", num(0.01)),
        ("blend", scx_lab::case::Value::Text("round".into())),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let case = load(include_str!("../cases/two_cylinders.rhai"), &point).unwrap();
    let (m, body) = run_mode_body(&case, Mode::Sample);
    assert!(m.not_made.is_none(), "{:?}", m.not_made);
    assert!(m.findings.is_empty(), "{:?}", m.findings);
    assert!(body.is_some());
}
