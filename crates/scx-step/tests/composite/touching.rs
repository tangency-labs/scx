// Written for solidcorex. Apache-2.0.
//! A ply whose laid shape is two closed shells with an edge in common: a box and a tetrahedron on
//! one of its edges, in it and written the other way round (the box's hollow), or outside.

use std::collections::BTreeMap;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_step::{
    BuildError, Built, ImportWarning, ReadOptions, SolidOrSheet, Waits, build_bodies, build_body,
    import,
};

use super::file::{FOUR, File, plate};

type P = [f64; 3];

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    on(Settings::new(), f)
}

fn on<R>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn less(a: P, b: P) -> P {
    [0, 1, 2].map(|k| a[k] - b[k])
}

fn dot(a: P, b: P) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}

/// The closed shell of the convex solid whose faces are `faces`, facing out, or in where `inward`.
/// `edges` has the edges already in the file.
fn skin(f: &mut File, faces: &[Vec<P>], inward: bool, edges: &mut BTreeMap<String, u64>) -> u64 {
    let all: Vec<P> = faces.iter().flatten().copied().collect();
    let middle = [0, 1, 2].map(|k| all.iter().map(|p| p[k]).sum::<f64>() / all.len() as f64);
    let mut ids = Vec::new();
    for face in faces {
        let mut face = face.clone();
        let normal = |c: &[P]| {
            let (a, b) = (less(c[1], c[0]), less(c[2], c[0]));
            [0, 1, 2].map(|k| a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3])
        };
        if (dot(normal(&face), less(face[0], middle)) < 0.0) != inward {
            face.reverse();
        }
        let mut uses = Vec::new();
        for (k, &a) in face.iter().enumerate() {
            let b = face[(k + 1) % face.len()];
            let forward = format!("{a:?}") < format!("{b:?}");
            let (from, to) = if forward { (a, b) } else { (b, a) };
            let name = format!("{from:?}{to:?}");
            let edge = edges.get(&name).copied().unwrap_or_else(|| {
                let ends = [from, to].map(|p| {
                    let vertex = format!("{p:?}");
                    edges.get(&vertex).copied().unwrap_or_else(|| {
                        let at = f.point(p);
                        let v = f.add(format!("VERTEX_POINT('',#{at})"));
                        edges.insert(vertex, v);
                        v
                    })
                });
                let (o, d) = (f.point(from), f.direction(less(to, from)));
                let v = f.add(format!("VECTOR('',#{d},1.)"));
                let l = f.add(format!("LINE('',#{o},#{v})"));
                let e = f.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", ends[0], ends[1]));
                edges.insert(name.clone(), e);
                e
            });
            let sense = if forward { "T" } else { "F" };
            uses.push(format!(
                "#{}",
                f.add(format!("ORIENTED_EDGE('',*,*,#{edge},.{sense}.)"))
            ));
        }
        let l = f.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = f.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let o = f.point(face[0]);
        let z = f.direction(normal(&face));
        let x = f.direction(less(face[1], face[0]));
        let axes = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        let plane = f.add(format!("PLANE('',#{axes})"));
        let face = f.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"));
        ids.push(format!("#{face}"));
    }
    f.add(format!("CLOSED_SHELL('',({}))", ids.join(",")))
}

/// The faces of the box from 0 to `size`.
fn boxed(size: P) -> Vec<Vec<P>> {
    let mut faces = Vec::new();
    for k in 0..3 {
        for end in [0.0, size[k]] {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            faces.push(
                [
                    (0.0, 0.0),
                    (size[i], 0.0),
                    (size[i], size[j]),
                    (0.0, size[j]),
                ]
                .map(|(a, b)| {
                    let mut p = [0.0; 3];
                    (p[k], p[i], p[j]) = (end, a, b);
                    p
                })
                .to_vec(),
            );
        }
    }
    faces
}

/// One ply on a plate, its shape the box 12 x 11 x 8 and the tetrahedron, written inside out, on the
/// box's upright edge at 0: in the box, or outside it.
fn ply(inside: bool, reversed: bool) -> File {
    let mut f = plate("PLY_LAMINATE", &FOUR[..1], 0.0).file;
    let mut edges = BTreeMap::new();
    let outer = skin(&mut f, &boxed([12.0, 11.0, 8.0]), false, &mut edges);
    let s = if inside { 1.0 } else { -1.0 };
    let c = [
        [0.0; 3],
        [0.0, 0.0, 8.0],
        [s * 4.0, 2.0, 4.0],
        [s, 4.0, 5.0],
    ];
    let faces: Vec<Vec<P>> = (0..4)
        .map(|off| (0..4).filter(|&k| k != off).map(|k| c[k]).collect())
        .collect();
    let inner = skin(&mut f, &faces, true, &mut edges);
    let shells = if reversed {
        [inner, outer]
    } else {
        [outer, inner]
    };
    // the ply's sheet model is the last: the part's own comes first
    let at = f.text.rfind("SHELL_BASED_SURFACE_MODEL(").unwrap();
    let end = at + f.text[at..].find(';').unwrap();
    let model = format!(
        "SHELL_BASED_SURFACE_MODEL('',(#{},#{}))",
        shells[0], shells[1]
    );
    f.text.replace_range(at..end, &model);
    f
}

/// The volume of `b`, a sound solid.
fn solid(b: &Built) -> f64 {
    let found = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
    let clean = found.list.is_empty() && found.undecided.is_empty();
    assert!(clean && found.class == Class::Solid, "{found:?}");
    assert!(b.kind == SolidOrSheet::Solid && b.surfaces.is_none());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::default(), Budget::unlimited());
    let v = volume(&b.body, accuracy, &mut scratch, &mut budget, &Stop::new());
    v.unwrap().value
}

fn non_manifold(why: &BuildError) -> bool {
    let waits = Waits::NonManifold;
    matches!(why, BuildError::Pending { waits: w, .. } if *w == waits)
}

/// The box holds 12 * 11 * 8 = 1056 and the tetrahedron 8 * (4 * 4 - 2 * 1) / 6 = 56 / 3. The one in
/// the box is its hollow, and no way to build the ply gives a solid of either: the shape is one body,
/// refused as such. Outside, `build_bodies` and `import` give both, and say that they may overlap;
/// `build_body`, which makes one body, refuses the two.
#[test]
fn a_hollow_that_touches_its_solid_is_refused_in_a_ply_built_body_by_body() {
    for (inside, reversed) in [(true, false), (true, true), (false, false), (false, true)] {
        let f = ply(inside, reversed);
        let ex = f.exchange();
        let opts = ReadOptions::default();
        let c = scx_step::composite::read(&ex, &opts);
        assert!(c.faults.is_empty(), "{:?}", c.faults);
        let shapes = c.plies.iter().flat_map(|p| &p.shapes);
        let two = shapes
            .flat_map(|s| &s.bodies)
            .filter(|b| b.shells.len() == 2);
        let two: Vec<_> = two.collect();
        let [body] = two[..] else {
            panic!("{} bodies", two.len())
        };
        let made = run(|cx| build_body(&ex, body, &opts, cx));
        assert!(non_manifold(&made.unwrap_err()));

        let made = run(|cx| build_bodies(&ex, body, &opts, cx));
        let whole = run(|cx| import(&ex, &opts, cx)).unwrap();
        if inside {
            let [(plan, Err(why))] = &made.bodies[..] else {
                panic!("{} bodies", made.bodies.len())
            };
            assert!(non_manifold(why) && plan.shells == body.shells);
            assert!(made.warnings.is_empty());
            assert_eq!(whole.layers.len(), 0);
            assert!(matches!(&whole.layers_unbuilt[..], [u] if non_manifold(&u.why)));
            let kept = opts.keeping_refused_as_surfaces();
            let made = run(|cx| build_bodies(&ex, body, &kept, cx));
            let [(_, Ok(b))] = &made.bodies[..] else {
                panic!("{} bodies", made.bodies.len())
            };
            assert!(b.surfaces.is_some() && b.kind == SolidOrSheet::Sheet);
            assert_eq!(b.body.faces().len(), 10);
            // Nor on a grant that holds the tetrahedron's build and not the box's.
            for grant in (0..=2000).step_by(100) {
                for opts in [&opts, &kept] {
                    let with = Settings::new().with_budget(grant);
                    let made = on(with, |cx| build_bodies(&ex, body, opts, cx));
                    let [(_, one)] = &made.bodies[..] else {
                        panic!("grant {grant}: {} bodies", made.bodies.len())
                    };
                    assert!(one.as_ref().map_or(true, |b| b.surfaces.is_some()));
                    let whole = on(with, |cx| import(&ex, opts, cx)).unwrap();
                    assert!(whole.layers.iter().all(|b| b.surfaces.is_some()));
                }
            }
            continue;
        }
        let mut want = [1056.0, 56.0 / 3.0];
        if reversed {
            want.reverse();
        }
        let built: Vec<&Built> = (made.bodies.iter())
            .map(|(_, made)| made.as_ref().unwrap())
            .collect();
        for of in [built, whole.layers.iter().collect()] {
            assert_eq!(of.len(), 2);
            for (b, v) in of.into_iter().zip(want) {
                assert!((solid(b) - v).abs() < 1e-9 * v, "{} vs {v}", solid(b));
            }
        }
        let apart = [ImportWarning::ClosedShellsApart {
            model: body.entity,
            shells: 2,
        }];
        assert_eq!(made.warnings, apart);
        assert!(whole.read.report.warnings.contains(&apart[0]));
    }
}
