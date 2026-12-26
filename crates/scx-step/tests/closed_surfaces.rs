// Written for solidcorex. Apache-2.0.
//! PF7473: a body is written with every face it has. A closed surface (a shell round a region
//! that holds no material) is a `SHELL_BASED_SURFACE_MODEL` of a `CLOSED_SHELL`, and a wall
//! that closes a hollow only together with a solid's faces an `OPEN_SHELL` beside the solid.
//! Every volume and area is the closed form of the boxes and the can.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{Faces, Membership, Rule, merge};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, ClosedModels, ReadOptions, SolidOrSheet, import};

#[path = "closed_surfaces/sides.rs"]
mod sides;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    scx_make::block(
        &at(o),
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `body` with no material: each of its solid regions made empty.
fn emptied(body: &Brep) -> Brep {
    let solid: Vec<_> = body
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.id())
        .collect();
    let mut draft = body.edit();
    for r in solid {
        draft.region_mut(r).unwrap().solid = false;
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The cells of `a` and `b`, those `solid` takes solid, with every face between two cells.
fn cells(a: &Brep, b: &Brep, solid: &dyn Fn(Membership) -> bool) -> Brep {
    run(|cx| {
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid,
            faces: Faces::Where(&every),
        };
        merge(&[a, b], cx).unwrap().select(&rule, cx).unwrap().body
    })
}

fn measured(b: &Brep) -> (f64, f64) {
    run(|cx| {
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let mut budget = cx.budget();
        let v = volume(b, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        let a = area(b, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        (v.value, a.value)
    })
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "{a} vs {b}");
}

fn text(body: &Brep) -> String {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new("Hull", body)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text
}

fn read(text: &str, closed: ClosedModels) -> Vec<Built> {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let opts = ReadOptions::default().reading_closed_models(closed);
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    for b in &imp.built {
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    }
    imp.built
}

/// How many `CLOSED_SHELL`s, `OPEN_SHELL`s, surface models and solids `text` has.
fn counts(text: &str) -> [usize; 4] {
    [
        "=CLOSED_SHELL(",
        "=OPEN_SHELL(",
        "=SHELL_BASED_SURFACE_MODEL('Hull',",
        "=MANIFOLD_SOLID_BREP('Hull',",
    ]
    .map(|w| text.replace(' ', "").matches(w).count())
}

/// Writes the closed surface of `solid` and reads it back both ways: as the surface it is, and
/// by default as the solid it encloses, as other systems mean such a file.
fn closed_surface(solid: &Brep, enclosed: f64, skin: f64) {
    let text = text(&emptied(solid));
    assert_eq!(counts(&text), [1, 0, 1, 0], "{text}");
    assert!(text.contains("MANIFOLD_SURFACE_SHAPE_REPRESENTATION"));
    assert!(!text.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"));

    let read_as = |closed| {
        let mut built = read(&text, closed);
        assert_eq!(built.len(), 1);
        built.remove(0)
    };
    let surface = read_as(ClosedModels::Surfaces);
    assert_eq!(surface.kind, SolidOrSheet::Sheet);
    assert_eq!(surface.name, "Hull");
    assert!(surface.body.regions().all(|r| !r.is_solid()));
    assert_eq!(surface.body.regions().count(), 2, "it still closes");
    close(measured(&surface.body).1, skin);
    // What was read is written as it was.
    assert_eq!(counts(&self::text(&surface.body)), [1, 0, 1, 0]);

    let solid = read_as(ClosedModels::Solids);
    assert_eq!(solid.kind, SolidOrSheet::Solid);
    let (v, a) = measured(&solid.body);
    close(v, enclosed);
    close(a, skin);
}

#[test]
fn a_closed_box_surface_is_written_and_read_back() {
    // 40 x 30 x 10: area 2 (1200 + 400 + 300) = 3800.
    let solid = block([0.0; 3], [40.0, 30.0, 10.0]);
    closed_surface(&solid, 12000.0, 3800.0);
}

#[test]
fn a_closed_can_surface_is_written_and_read_back() {
    // Radius 5, height 10: two lids of 25 pi and a side of 100 pi.
    let doc = Document::default();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
    let can = scx_make::cylinder(&at([0.0; 3]), r, h, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    closed_surface(&can, 250.0 * PI, 150.0 * PI);
}

#[test]
fn a_lid_over_a_pocket_is_written_beside_its_solid() {
    // A cube of 10 with a pocket of 4 x 4 x 4 in its top, the pocket's mouth closed by a face:
    // nothing solid on either side of it, and with the pocket's own walls it closes a hollow.
    let cube = block([0.0; 3], [10.0; 3]);
    let pocket = block([3.0, 3.0, 6.0], [4.0; 3]);
    let body = cells(&cube, &pocket, &|m| m.bits() == 1);
    assert_eq!(body.regions().count(), 3, "outside, the solid, the hollow");
    let text = text(&body);
    assert_eq!(counts(&text), [1, 1, 1, 1], "{text}");
    for closed in [ClosedModels::Solids, ClosedModels::Surfaces] {
        let built = read(&text, closed);
        assert_eq!(built.len(), 2);
        for b in &built {
            let (v, a) = measured(&b.body);
            match b.kind {
                SolidOrSheet::Solid => {
                    close(v, 1000.0 - 64.0);
                    // The mouth of 16 is gone and the pocket's floor and four sides are there.
                    close(a, 600.0 - 16.0 + 5.0 * 16.0);
                }
                SolidOrSheet::Sheet => close(a, 16.0),
            }
        }
    }
}

#[test]
fn two_empty_cells_are_written_as_two_closed_shells() {
    // Two unit cubes side by side with the face between them, and nothing solid: the face is
    // in the shell of each, as a face between two solids is.
    let body = cells(
        &block([0.0; 3], [1.0; 3]),
        &block([1.0, 0.0, 0.0], [1.0; 3]),
        &|_| false,
    );
    assert_eq!(body.faces().len(), 11);
    let text = text(&body);
    assert_eq!(counts(&text), [2, 0, 1, 0], "{text}");
    assert_eq!(text.matches("ADVANCED_FACE").count(), 12);
}

#[test]
fn a_solid_floating_in_a_closed_surface_is_written_with_it() {
    let body = cells(
        &block([0.0; 3], [10.0; 3]),
        &block([4.0; 3], [2.0; 3]),
        &|m| m == Membership::BOTH,
    );
    let text = text(&body);
    assert_eq!(counts(&text), [2, 0, 1, 1], "{text}");
    let built = read(&text, ClosedModels::Surfaces);
    assert_eq!(built.len(), 2);
    for b in &built {
        let (v, a) = measured(&b.body);
        match b.kind {
            SolidOrSheet::Solid => {
                close(v, 8.0);
                close(a, 24.0);
            }
            SolidOrSheet::Sheet => close(a, 600.0),
        }
    }
}

/// The closed surface of the cube `[-2, 2]^3` with a solid square bipyramid inside (volume
/// `2 * 16 / 3`) whose equator lies on the cube's walls, or that in the empty cube `[-4, 4]^3`.
/// The cells above and below the bipyramid each have solid faces, so neither is a shell of
/// walls alone, and the ten faces of the small cube share no cell inside it: only what is
/// outside it.
fn cube_round_a_bipyramid(enclosed: bool) -> Brep {
    let corners = [
        [-2.0, -2.0, 0.0],
        [2.0, -2.0, 0.0],
        [2.0, 2.0, 0.0],
        [-2.0, 2.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let mut rings = Vec::new();
    for i in 0..4 {
        let next = (i + 1) % 4;
        rings.push([i, next, 4]);
        rings.push([next, i, 5]);
    }
    let kernel = run(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let cube = block([-2.0; 3], [4.0; 3]);
    let round = block([-4.0; 3], [8.0; 3]);
    let mut all = vec![&kernel, &cube];
    if enclosed {
        all.push(&round);
    }
    run(|cx| {
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &|m: Membership| m.bits() & 1 == 1,
            faces: Faces::Where(&every),
        };
        merge(&all, cx).unwrap().select(&rule, cx).unwrap().body
    })
}

/// The volume each `CLOSED_SHELL` of `text` states, in the file's order, from its loops as
/// written: each runs counter-clockwise about its face's outward normal, which the plane's
/// normal and the face's sense must agree with. Every face is a plane polygon with one bound.
fn stated_volumes(text: &str) -> Vec<f64> {
    let entities: std::collections::BTreeMap<u64, &str> = text
        .lines()
        .filter_map(|l| {
            l.trim()
                .strip_prefix('#')?
                .trim_end_matches(';')
                .split_once('=')
        })
        .filter_map(|(id, e)| Some((id.trim().parse().ok()?, e.trim())))
        .collect();
    let refs = |e: &str| -> Vec<u64> {
        e.split('#')
            .skip(1)
            .map(|r| {
                let end = r.find(|c: char| !c.is_ascii_digit()).unwrap_or(r.len());
                r[..end].parse().unwrap()
            })
            .collect()
    };
    let forward = |e: &str| e.trim_end_matches(')').trim().ends_with(".T.");
    let triple = |id: u64| -> [f64; 3] {
        let e = entities[&id];
        let list = &e[e.rfind('(').unwrap() + 1..e.find(')').unwrap()];
        let v: Vec<f64> = list.split(',').map(|x| x.trim().parse().unwrap()).collect();
        [v[0], v[1], v[2]]
    };
    let start = |oriented: u64| -> [f64; 3] {
        let use_ = entities[&oriented];
        let edge = entities[&refs(use_)[0]];
        let end = usize::from(forward(use_) != forward(edge));
        triple(refs(entities[&refs(edge)[end]])[0])
    };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mut out = Vec::new();
    for shell in entities.values().filter(|e| e.starts_with("CLOSED_SHELL")) {
        let mut volume = 0.0;
        for face in refs(shell) {
            let face = entities[&face];
            let [bound, plane] = refs(face)[..] else {
                panic!("{face}")
            };
            let mut ring: Vec<[f64; 3]> = refs(entities[&refs(entities[&bound])[0]])
                .into_iter()
                .map(start)
                .collect();
            if !forward(entities[&bound]) {
                ring.reverse();
            }
            let axis = refs(entities[&refs(entities[&plane])[0]])[1];
            let (normal, mut turn) = (triple(axis), 0.0);
            for k in 0..ring.len() {
                let c = cross(ring[k], ring[(k + 1) % ring.len()]);
                turn += dot(c, normal);
                // The cone from the origin over the face: its height times its area / 3.
                volume += dot(ring[0], c) / 6.0;
            }
            assert_eq!(turn > 0.0, forward(face), "the loop and the normal agree");
        }
        out.push(volume);
    }
    out
}

#[test]
fn a_closed_surface_whose_cells_differ_is_written_outward() {
    for enclosed in [false, true] {
        let body = cube_round_a_bipyramid(enclosed);
        let text = text(&body);
        let shells = if enclosed { 3 } else { 2 };
        assert_eq!(counts(&text), [shells, 0, 1, 1], "{text}");
        // The file's own senses, before a reader turns a shell written inside out.
        let mut volumes = stated_volumes(&text);
        volumes.sort_by(f64::total_cmp);
        close(volumes[0], 32.0 / 3.0);
        close(volumes[1], 64.0);
        if enclosed {
            close(volumes[2], 512.0);
        }
        // `read` allows no note, so no `TurnedShell`.
        let built = read(&text, ClosedModels::Surfaces);
        let skin: f64 = built
            .iter()
            .filter(|b| b.kind == SolidOrSheet::Sheet)
            .map(|b| measured(&b.body).1)
            .sum();
        close(skin, if enclosed { 96.0 + 384.0 } else { 96.0 });
    }
}

#[test]
fn every_closed_shell_states_the_volume_it_encloses() {
    let solid = block([1.0, 2.0, 3.0], [40.0, 30.0, 10.0]);
    for body in [&solid, &emptied(&solid)] {
        let v = stated_volumes(&text(body));
        assert_eq!(v.len(), 1);
        close(v[0], 12000.0);
    }
}
