// Written for solidcorex. Apache-2.0.
//! Solids that overlap in one mesh are one solid: `reconstruct`, `faceted` and a mesh as a
//! Boolean's tool count what they share once (row `PF8084`), and those that touch are joined
//! (row `PF8083`), whatever the order of the solids and triangles and whatever the fit. Volumes
//! by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, PI, TAU};

use scx_boolean::BooleanOp;
use scx_brep::op::{Outcome, PlainCx, Removal, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Fit, Form, MeshError, MeshRefusal, Proof, Reconstructed, Short, TriMesh, Weld, faceted,
    mesh_boolean, reconstruct, weld, weld_without_repeats,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

type Soup = Vec<[Point3; 3]>;

/// The box from `lo` to `hi`, facing out, or in as a cavity.
fn cuboid(lo: [f64; 3], hi: [f64; 3], out: bool) -> Soup {
    let c = |i: usize| {
        let [x, y, z] = [0, 1, 2].map(|k| if i >> k & 1 == 0 { lo[k] } else { hi[k] });
        Point3 { x, y, z }
    };
    let faces = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut soup = Soup::new();
    for f in faces {
        let mut q = f.map(c);
        if !out {
            q.reverse();
        }
        soup.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
    }
    soup
}

/// The upright prism over a regular polygon of `n` corners at `radius` about the axis `(x, y)`,
/// the first corner at `from` radians, from `z[0]` to `z[1]`.
fn round(n: u32, radius: f64, from: f64, [x, y]: [f64; 2], z: [f64; 2]) -> Soup {
    let at = |i: u32, z: f64| {
        let a = from + TAU * f64::from(i % n) / f64::from(n);
        Point3 {
            x: x + radius * cos(a),
            y: y + radius * sin(a),
            z,
        }
    };
    let mut soup = Soup::new();
    for i in 0..n {
        let j = i + 1;
        soup.push([at(i, z[0]), at(j, z[0]), at(j, z[1])]);
        soup.push([at(i, z[0]), at(j, z[1]), at(i, z[1])]);
        if (1..n - 1).contains(&i) {
            soup.push([at(0, z[0]), at(j, z[0]), at(i, z[0])]);
            soup.push([at(0, z[1]), at(i, z[1]), at(j, z[1])]);
        }
    }
    soup
}

fn run(mesh: &TriMesh, fit: f64) -> Result<Reconstructed, MeshError> {
    let deviation = Length::from_mm(fit);
    reconstruct(
        mesh,
        Fit { deviation },
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn volume_of(body: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = plain.cx(&doc);
    volume(
        body,
        accuracy,
        cx.scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// How many faces `body` has, and shells round its material (each is counted once more round the
/// void on its other side, which is left out).
fn counts(body: &Brep) -> [usize; 2] {
    let solid = body.regions().filter(|r| r.is_solid());
    [
        body.faces().count(),
        solid.map(|r| r.shells().count()).sum(),
    ]
}

/// Every order of `n` things.
fn orders(n: usize) -> Vec<Vec<usize>> {
    let Some(last) = n.checked_sub(1) else {
        return vec![Vec::new()];
    };
    let shorter = orders(last);
    (0..n)
        .flat_map(|at| {
            shorter.iter().map(move |o| {
                let mut o = o.clone();
                o.insert(at, last);
                o
            })
        })
        .collect()
}

/// The shells as one mesh in every order of them, each shell's triangles started at a few places.
fn meshes(shells: &[Soup]) -> Vec<TriMesh> {
    let mut all = Vec::new();
    for order in orders(shells.len()) {
        for start in [0, 5, 9] {
            let turned = order.iter().flat_map(|&i| {
                let mut s = shells[i].clone();
                s.rotate_left(start);
                s
            });
            let soup: Soup = turned.collect();
            all.push(weld(&soup, Weld::Exact, &Document::default()).unwrap());
        }
    }
    all
}

/// What is wrong with the joined body of `mesh`: nothing where it has the volume `want` within
/// `within`, is sound, and says that it was joined and that its distance is not proved.
fn fault(mesh: &TriMesh, fit: f64, want: f64, within: f64) -> Option<String> {
    let r = match run(mesh, fit) {
        Ok(r) => r,
        Err(e) => return Some(format!("{e:?}")),
    };
    let v = volume_of(&r.body);
    let doc = Document::default();
    let full = scx_check::check(&r.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let mut listed: Vec<usize> = r
        .faces
        .iter()
        .flat_map(|f| f.triangles.iter().map(|t| t.index()))
        .collect();
    listed.sort_unstable();
    let told = matches!(r.form, Form::Joined { .. })
        && r.proof == Proof::Unproven { why: Short::Joined }
        && listed.into_iter().eq(0..mesh.triangles().len());
    let good = (v - want).abs() <= within && full.is_clean() && told;
    (!good).then(|| format!("volume {v}, {:?}, {:?}", full.list, r.form))
}

/// The same of the mesh's facets, and of the mesh taken as a tool from a block of `room` around it.
fn facet_fault(mesh: &TriMesh, room: &Brep, want: f64) -> Option<String> {
    let doc = Document::default();
    let fit = Fit {
        deviation: Length::from_mm(1e-3),
    };
    let clean = |b: &Brep| {
        scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full)
            .unwrap()
            .is_clean()
    };
    let facets = match faceted(mesh, fit, &mut PlainCx::new().cx(&doc)) {
        Ok(f) => f.made.body,
        Err(e) => return Some(format!("facets: {e:?}")),
    };
    let v = volume_of(&facets);
    if (v - want).abs() > 1e-6 || !clean(&facets) {
        return Some(format!("facets: {v}"));
    }
    let cut = match mesh_boolean(
        room,
        mesh,
        BooleanOp::Subtract,
        fit,
        &mut PlainCx::new().cx(&doc),
    ) {
        Ok(r) => r.done.body,
        Err(e) => return Some(format!("cut: {e:?}")),
    };
    let left = volume_of(room) - volume_of(&cut);
    ((left - want).abs() > 1e-6 || !clean(&cut)).then(|| format!("cut: {left}"))
}

/// Block 20 x 20 x 20 with a 10 x 10 x 10 cavity and a bar, 7041, 6546 and 7060 mm3 (the pin's
/// answers at a fit of 0.05, and 23, 18 and 20 too many at 0.002); two cubes half in each other,
/// sharing a corner, and one inside the other (the pin counts what they share twice).
#[test]
fn overlapping_solids_count_what_they_share_once_in_every_order() {
    let block = || cuboid([0.0; 3], [20.0; 3], true);
    let bar = || cuboid([-10.0, 4.0, 14.0], [6.0, 6.0, 16.0], true);
    let cases = [
        (
            "bar at a corner of the cavity",
            vec![block(), bar(), cuboid([5.0; 3], [15.0; 3], false)],
            7041.0,
        ),
        (
            "cavity on the block's wall",
            vec![block(), bar(), cuboid([0.0, 5.0, 5.0], [15.0; 3], false)],
            6546.0,
        ),
        (
            "bar through the wall",
            vec![
                block(),
                cuboid([10.0, 9.0, 9.0], [30.0, 11.0, 11.0], true),
                cuboid([5.0; 3], [15.0; 3], false),
            ],
            7060.0,
        ),
        (
            "half in each other",
            vec![block(), cuboid([10.0, 0.0, 0.0], [30.0, 20.0, 20.0], true)],
            12000.0,
        ),
        (
            "sharing a corner",
            vec![block(), cuboid([10.0; 3], [30.0; 3], true)],
            15000.0,
        ),
        (
            "one inside the other",
            vec![block(), cuboid([5.0; 3], [15.0; 3], true)],
            8000.0,
        ),
    ];
    let room = weld(
        &cuboid([-20.0; 3], [40.0; 3], true),
        Weld::Exact,
        &Document::default(),
    );
    let room = run(&room.unwrap(), 0.05).unwrap().body;
    let mut wrong = Vec::new();
    for (name, shells, want) in &cases {
        for (i, m) in meshes(shells).iter().enumerate() {
            for fit in [0.05, 0.002] {
                wrong.extend(fault(m, fit, *want, 1e-6).map(|w| (name, i, fit, w)));
            }
            wrong.extend(facet_fault(m, &room, *want).map(|w| (name, i, 0.0, w)));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// Three bars 20 x 4 x 4 through one another at one place: 3 x 320 less twice the shared 64.
/// And three cubes of 10 up a diagonal, 3 mm a step.
#[test]
fn three_solids_that_overlap_are_one() {
    let bars = vec![
        cuboid([-10.0, -2.0, -2.0], [10.0, 2.0, 2.0], true),
        cuboid([-2.0, -10.0, -2.0], [2.0, 10.0, 2.0], true),
        cuboid([-2.0, -2.0, -10.0], [2.0, 2.0, 10.0], true),
    ];
    // The first two share 7 x 7 x 7, the last two too, the first and last 4 x 4 x 4, which is all
    // three: 3000 - 343 - 343 - 64 + 64.
    let steps = vec![
        cuboid([0.0; 3], [10.0; 3], true),
        cuboid([3.0; 3], [13.0; 3], true),
        cuboid([6.0; 3], [16.0; 3], true),
    ];
    let mut wrong = Vec::new();
    for (name, shells, want) in [("bars", bars, 832.0), ("steps", steps, 2314.0)] {
        for (i, m) in meshes(&shells).iter().enumerate() {
            wrong.extend(fault(m, 0.05, want, 1e-6).map(|w| (name, i, w)));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// A round bar of radius 3 (64 sides) 10 mm into the block and 10 out of it, made a cylinder:
/// 8000 + 90 pi. A square prism turned an eighth in another, 30 and 20 high: 30 x 400 and 20 x
/// (400 - the octagon they share, 8 x 10^2 tan(pi/8)).
#[test]
fn a_round_bar_and_a_turned_block_are_joined() {
    let pin = vec![
        cuboid([0.0; 3], [20.0; 3], true),
        round(64, 3.0, 0.0, [9.0, 11.0], [10.0, 30.0]),
    ];
    let half = 10.0 * 2f64.sqrt();
    let turned = vec![
        round(4, half, 0.0, [0.0, 0.0], [0.0, 20.0]),
        round(4, half, FRAC_PI_4, [0.0, 0.0], [-5.0, 25.0]),
    ];
    let octagon = 800.0 * (2f64.sqrt() - 1.0);
    let mut wrong = Vec::new();
    for (name, shells, want) in [
        ("round bar", pin, 8000.0 + 90.0 * PI),
        ("turned", turned, 30.0 * 400.0 + 20.0 * (400.0 - octagon)),
    ] {
        for (i, m) in meshes(&shells).iter().enumerate() {
            wrong.extend(fault(m, 0.05, want, 1e-5).map(|w| (name, i, w)));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// A bar that starts in a cavity and runs into its wall lies inside the block's outside, and still
/// shares material: 8000 - 1000 + 16 x 5.
#[test]
fn a_bar_from_a_cavity_into_its_wall_is_joined() {
    let shells = [
        cuboid([0.0; 3], [20.0; 3], true),
        cuboid([5.0; 3], [15.0; 3], false),
        cuboid([8.0, 8.0, 3.0], [12.0, 12.0, 10.0], true),
    ];
    let wrong: Vec<_> = meshes(&shells)
        .iter()
        .filter_map(|m| fault(m, 0.05, 7080.0, 1e-6))
        .collect();
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// The same block twice is one block: a hair apart as a mesh with two shells; at the very same
/// corners the weld refuses it, and is one shell once the repeats are taken out.
#[test]
fn one_solid_twice_is_one_solid() {
    let block = cuboid([0.0; 3], [20.0; 3], true);
    let near = cuboid([1e-6; 3], [20.0 + 1e-6; 3], true);
    let wrong: Vec<_> = meshes(&[block.clone(), near])
        .iter()
        .filter_map(|m| fault(m, 0.05, 8000.0, 1e-2))
        .collect();
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );

    let twice: Soup = block.iter().chain(&block).copied().collect();
    let doc = Document::default();
    let refused = weld(&twice, Weld::Exact, &doc);
    assert!(
        matches!(
            refused,
            Err(MeshError::Refused(
                MeshRefusal::Winding { .. } | MeshRefusal::NonManifoldEdge { .. }
            ))
        ),
        "{refused:?}"
    );
    let once = weld_without_repeats(&twice, None, Weld::Exact, &doc).unwrap();
    let r = run(&once.mesh, 0.05).unwrap();
    assert!((volume_of(&r.body) - 8000.0).abs() < 1e-6);
}

/// Two boxes on one another, 10 x 10 x 10 and 10 x 10 x 8, share a whole face corner for corner:
/// one closed box of 1000 + 800 mm3 and 6 faces with one shell, the 2 pairs of the shared face
/// named and said. Where the upper box is 5 x 8 x 10 the two share part of a face, no triangle of one
/// is on a triangle of the other, and they are joined as before: 1000 + 400.
#[test]
fn boxes_that_share_a_whole_face_are_one_box() {
    let block = cuboid([0.0; 3], [10.0; 3], true);
    let whole = cuboid([0.0, 0.0, 10.0], [10.0, 10.0, 18.0], true);
    for mesh in meshes(&[block.clone(), whole]) {
        assert_eq!(mesh.fins().len(), 2);
        assert_eq!((mesh.triangles().len(), mesh.positions().len()), (20, 12));
        mesh.check_closed().unwrap();
        let r = run(&mesh, 1e-3).unwrap();
        assert!((volume_of(&r.body) - 1800.0).abs() < 1e-6);
        assert_eq!(counts(&r.body), [6, 1]);
        let doc = Document::default();
        let full = scx_check::check(&r.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(full.is_clean(), "{:?}", full.list);
        let said = WarningKind::FinsRemoved { pairs: 2 };
        assert_eq!(r.warnings.iter().filter(|w| w.kind == said).count(), 1);
    }
    let part = cuboid([2.0, 1.0, 10.0], [7.0, 9.0, 20.0], true);
    for mesh in meshes(&[block, part]) {
        assert!(mesh.fins().is_empty());
        assert_eq!(fault(&mesh, 1e-3, 1400.0, 1e-6), None);
    }
}

/// A box and a cavity on the same triangles bound nothing: the mesh has no triangle left, all 12
/// pairs named, and no body is made of it.
#[test]
fn a_mesh_of_nothing_but_fins_is_refused_as_empty() {
    let block = cuboid([0.0; 3], [10.0; 3], true);
    let turned = block.iter().map(|&[a, b, c]| [a, c, b]);
    let soup: Soup = block.iter().copied().chain(turned).collect();
    let mesh = weld(&soup, Weld::Exact, &Document::default()).unwrap();
    assert_eq!((mesh.triangles().len(), mesh.fins().len()), (0, 12));
    let e = run(&mesh, 1e-3).unwrap_err();
    assert!(matches!(e, MeshError::Refused(MeshRefusal::Empty)), "{e:?}");

    // The cavity's sides divided along their other diagonals: no triangle is on another, so
    // there is no fin, and four triangles are on each edge of the box.
    let soup = [block, cuboid([0.0; 3], [10.0; 3], false)].concat();
    let e = weld(&soup, Weld::Exact, &Document::default()).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::NonManifoldEdge { .. })),
        "{e:?}"
    );
}

/// Solids that stand apart, or in a cavity of another and clear of it, share nothing: each keeps
/// the form of a mesh without overlaps, 8125 and 8000 - 1000 + 125, and the body is sound.
#[test]
fn solids_clear_of_each_other_are_not_joined() {
    let block = || cuboid([0.0; 3], [20.0; 3], true);
    let hollow = || cuboid([5.0; 3], [15.0; 3], false);
    let cases = [
        (
            "apart",
            vec![block(), cuboid([25.0; 3], [30.0; 3], true)],
            8125.0,
            2,
        ),
        (
            "past the resolution",
            vec![
                block(),
                cuboid([20.00002, 5.0, 5.0], [30.00002, 15.0, 15.0], true),
            ],
            9000.0,
            2,
        ),
        (
            "in the cavity",
            vec![block(), hollow(), cuboid([7.0; 3], [12.0; 3], true)],
            7125.0,
            3,
        ),
    ];
    let doc = Document::default();
    let deviation = Length::from_mm(1e-3);
    let mut wrong = Vec::new();
    for (name, shells, want, apart) in &cases {
        for (i, m) in meshes(shells).iter().enumerate() {
            let made = run(m, 0.05).map(|r| (matches!(r.form, Form::Joined { .. }), r.body));
            let facets = faceted(m, Fit { deviation }, &mut PlainCx::new().cx(&doc));
            for got in [made, facets.map(|f| (false, f.made.body))] {
                let (joined, body) = match got {
                    Ok(got) => got,
                    Err(e) => {
                        wrong.push((name, i, format!("{e:?}")));
                        continue;
                    }
                };
                let v = volume_of(&body);
                let full = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full);
                let full = full.unwrap();
                let [_, shells] = counts(&body);
                let good = !joined && (v - want).abs() <= 1e-6 && shells == *apart;
                if !(good && full.is_clean()) {
                    wrong.push((
                        name,
                        i,
                        format!("joined {joined}, {v}, {shells} shells, {:?}", full.list),
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// Solids that touch are joined, in every order of them (row `PF8083`): on a part of a face, on an
/// island in one, in a row, within the resolution (half of it apart: the union closes the gap),
/// on the wall of a cavity, on a part of an edge, and with an edge on a face. No face is left
/// inside; where they meet along a line only, both keep theirs, and the body is sound. The pin
/// joins those that share an area too, 9000, 2000 and 2360.
#[test]
fn solids_that_touch_are_one_sound_body() {
    let b = |lo, hi| cuboid(lo, hi, true);
    let ten = || b([0.0; 3], [10.0; 3]);
    let block = || b([0.0; 3], [20.0; 3]);
    let cases = [
        (
            "an island on a face",
            vec![block(), b([20.0, 5.0, 5.0], [30.0, 15.0, 15.0])],
            9000.0,
            [11, 1],
        ),
        (
            "part of a face",
            vec![ten(), b([10.0, 5.0, 5.0], [20.0, 15.0, 15.0])],
            2000.0,
            [12, 1],
        ),
        (
            "three in a row",
            vec![
                ten(),
                b([10.0, 2.0, 2.0], [20.0, 8.0, 8.0]),
                b([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]),
            ],
            2360.0,
            [16, 1],
        ),
        (
            "within the resolution",
            vec![ten(), b([10.0 + 5e-6, 2.0, 2.0], [20.0, 8.0, 8.0])],
            1360.0,
            [11, 1],
        ),
        (
            "on the wall of a cavity",
            vec![
                block(),
                cuboid([5.0; 3], [15.0; 3], false),
                b([5.0, 7.0, 7.0], [10.0, 12.0, 12.0]),
            ],
            7125.0,
            [17, 2],
        ),
        (
            "part of an edge",
            vec![ten(), b([10.0, 10.0, 3.0], [20.0, 20.0, 7.0])],
            1400.0,
            [12, 2],
        ),
        (
            "an edge on a face",
            vec![block(), round(4, 4.0, 0.0, [24.0, 10.0], [5.0, 15.0])],
            8320.0,
            [12, 2],
        ),
    ];
    let room = weld(
        &cuboid([-20.0; 3], [40.0; 3], true),
        Weld::Exact,
        &Document::default(),
    );
    let room = run(&room.unwrap(), 0.05).unwrap().body;
    let mut wrong = Vec::new();
    for (name, shells, want, parts) in &cases {
        for (i, m) in meshes(shells).iter().enumerate() {
            let why = [0.05, 0.002]
                .into_iter()
                .find_map(|fit| fault(m, fit, *want, 1e-3))
                .or_else(|| facet_fault(m, &room, *want));
            let count = run(m, 0.05).map(|r| counts(&r.body));
            if why.is_some() || count.as_ref().ok() != Some(parts) {
                wrong.push((name, i, why, count));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// A gap of half the resolution between two solids of a mesh, closed, is said by every read: the
/// body of `reconstruct` and of `faceted` keeps the removal's record, whose bounds hold the 36 mm2
/// of the small one's face and the gap over it and are at most both faces', and they and the mesh as a tool warn of it.
#[test]
fn a_gap_closed_between_two_solids_is_said() {
    let gap = [
        cuboid([0.0; 3], [10.0; 3], true),
        cuboid([10.0 + 5e-6, 2.0, 2.0], [20.0, 8.0, 8.0], true),
    ];
    let doc = Document::default();
    let fit = Fit {
        deviation: Length::from_mm(1e-3),
    };
    let room = weld(&cuboid([-20.0; 3], [40.0; 3], true), Weld::Exact, &doc);
    let room = run(&room.unwrap(), 0.05).unwrap().body;
    let kept = |b: &Brep| {
        matches!(b.removed(), [r] if r.how == Removal::Closed
            && (36.0 - 1e-6..=136.0).contains(&r.area)
            && (36.0 * 5e-6 * (1.0 - 1e-6)..=136.0 * 1.001e-5).contains(&r.bound))
    };
    let closed = WarningKind::FeatureRemoved {
        how: Removal::Closed,
    };
    let warned = |all: &[Warning]| all.iter().any(|w| w.kind == closed);
    for (i, m) in meshes(&gap).iter().enumerate() {
        let r = run(m, 0.05).unwrap();
        assert!(kept(&r.body), "{i}: {:?}", r.body.removed());
        assert!(warned(&r.warnings()), "{i}: {:?}", r.warnings());
        let f = faceted(m, fit, &mut PlainCx::new().cx(&doc)).unwrap().made;
        assert!(kept(&f.body), "{i}: {:?}", f.body.removed());
        assert!(warned(&f.warnings()), "{i}: {:?}", f.warnings());
        let mut plain = PlainCx::new();
        let cut = mesh_boolean(&room, m, BooleanOp::Subtract, fit, &mut plain.cx(&doc));
        let cut = cut.unwrap().done;
        assert!(
            warned(&cut.report.warnings),
            "{i}: {:?}",
            cut.report.warnings
        );
    }
}

/// Round bars of radius 3 (64 sides), each made a cylinder, that touch: standing on a block, lying
/// on it along one line, two side by side, and one in a cavity of its own size that is longer.
/// The volumes are the cylinders'.
#[test]
fn a_round_bar_that_touches_is_joined() {
    let block = || cuboid([0.0; 3], [20.0; 3], true);
    let nine_pi = 4.5 * TAU;
    let inward = |soup: Soup| -> Soup {
        soup.into_iter()
            .map(|[p, q, r]| [p, r, q])
            .collect::<Soup>()
    };
    let cases = [
        (
            "standing",
            vec![block(), round(64, 3.0, 0.0, [10.0, 10.0], [20.0, 30.0])],
            8000.0 + 10.0 * nine_pi,
            [8, 1],
        ),
        (
            "lying",
            vec![block(), round(64, 3.0, 0.0, [23.0, 10.0], [5.0, 15.0])],
            8000.0 + 10.0 * nine_pi,
            [9, 2],
        ),
        (
            "side by side",
            vec![
                round(64, 3.0, 0.0, [0.0, 0.0], [0.0, 10.0]),
                round(64, 3.0, TAU / 2.0, [6.0, 0.0], [2.0, 8.0]),
            ],
            16.0 * nine_pi,
            [6, 2],
        ),
        (
            "in its hole",
            vec![
                block(),
                inward(round(64, 3.0, 0.0, [10.0, 10.0], [5.0, 15.0])),
                round(64, 3.0, 0.0, [10.0, 10.0], [5.0 + 1e-7, 12.0]),
            ],
            8000.0 - 3.0 * nine_pi,
            [9, 2],
        ),
    ];
    let mut wrong = Vec::new();
    for (name, shells, want, parts) in &cases {
        for (i, m) in meshes(shells).iter().enumerate() {
            let why = fault(m, 0.05, *want, 1e-3);
            let count = run(m, 0.05).map(|r| counts(&r.body));
            if why.is_some() || count.as_ref().ok() != Some(parts) {
                wrong.push((name, i, why, count));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// Two boxes whose meshes share an edge, corner for corner, are refused by its name, as the pin
/// refuses them: four triangles run it.
#[test]
fn solids_on_one_mesh_edge_are_refused_by_name() {
    let ten = || cuboid([0.0; 3], [10.0; 3], true);
    for other in [
        cuboid([10.0, 10.0, 0.0], [20.0, 20.0, 10.0], true),
        cuboid([10.0, 0.0, 0.0], [20.0, 5.0, 10.0], true),
    ] {
        for shells in [[ten(), other.clone()], [other.clone(), ten()]] {
            let got = weld(&shells.concat(), Weld::Exact, &Document::default());
            assert!(
                matches!(
                    got,
                    Err(MeshError::Refused(MeshRefusal::NonManifoldEdge { .. }))
                ),
                "{got:?}"
            );
        }
    }
}

/// The same plate is refused in every order of the solids beside two cubes that overlap, and
/// beside a block with a pocket flush with its face.
#[test]
fn a_solid_with_no_side_is_refused_whatever_else_the_mesh_holds() {
    let plate = || cuboid([20.0 - 9e-6, 5.0, 8.0], [20.0 + 9e-6, 6.0, 9.0], true);
    let block = || cuboid([0.0; 3], [20.0; 3], true);
    let cubes = [
        cuboid([40.0; 3], [60.0; 3], true),
        cuboid([45.0; 3], [65.0; 3], true),
    ];
    let pocket = [
        cuboid([80.0; 3], [100.0; 3], true),
        cuboid([85.0, 85.0, 90.0], [95.0, 95.0, 100.0], false),
    ];
    let meets = |e: &MeshError| matches!(e, MeshError::Refused(MeshRefusal::ShellsMeet { .. }));
    let doc = Document::default();
    let deviation = Length::from_mm(1e-3);
    let mut wrong = Vec::new();
    for (name, [c, d]) in [("cubes", cubes), ("pocket", pocket)] {
        for (i, m) in meshes(&[block(), plate(), c, d]).iter().enumerate() {
            let facets = faceted(m, Fit { deviation }, &mut PlainCx::new().cx(&doc));
            if !run(m, 0.05).is_err_and(|e| meets(&e)) || !facets.is_err_and(|e| meets(&e)) {
                wrong.push((name, i));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A solid 1.8e-5 thick across a wall of the block, half of it either side, has no side to be on: it is
/// refused in every order, never joined in one and kept apart in another.
#[test]
fn a_solid_thinner_than_the_resolution_across_a_wall_is_refused() {
    let plate = cuboid([20.0 - 9e-6, 5.0, 8.0], [20.0 + 9e-6, 6.0, 9.0], true);
    let block = cuboid([0.0; 3], [20.0; 3], true);
    let meets = |e: &MeshError| matches!(e, MeshError::Refused(MeshRefusal::ShellsMeet { .. }));
    let mut wrong = Vec::new();
    for start in 0..12 {
        let mut plate = plate.clone();
        plate.rotate_left(start);
        for soup in [[block.clone(), plate.clone()], [plate, block.clone()]] {
            let m = weld(&soup.concat(), Weld::Exact, &Document::default()).unwrap();
            let deviation = Length::from_mm(1e-3);
            let doc = Document::default();
            let facets = faceted(&m, Fit { deviation }, &mut PlainCx::new().cx(&doc));
            if !run(&m, 0.05).is_err_and(|e| meets(&e)) || !facets.is_err_and(|e| meets(&e)) {
                wrong.push(start);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A tool of two solids run into each other, in a block of 40 and out of it (row `PF8110`): the
/// tool, what a cut takes, what the intersection holds, and what the union adds. Two bars 20 x 4 x
/// 4 share 4 x 4 x 3; two cubes of 10 share 125; and a cube of 20 with a post of 10 x 10 x 25, 15
/// of it in the cube, has a corner of 10 x 10 x 10 and 5 x 5 x 10 of the post in the block.
#[test]
fn a_tool_of_overlapping_solids_takes_what_they_share_once() {
    let doc = Document::default();
    let deviation = Length::from_mm(1e-3);
    let fit = Fit { deviation };
    let block = weld(&cuboid([0.0; 3], [40.0; 3], true), Weld::Exact, &doc).unwrap();
    let block = run(&block, 0.05).unwrap().body;
    let cases = [
        (
            "bars",
            cuboid([10.0, 18.0, 18.0], [30.0, 22.0, 22.0], true),
            cuboid([18.0, 10.0, 17.0], [22.0, 30.0, 21.0], true),
            [592.0, 63408.0, 592.0, 64000.0],
        ),
        (
            "corner",
            cuboid([10.0; 3], [20.0; 3], true),
            cuboid([15.0; 3], [25.0; 3], true),
            [1875.0, 62125.0, 1875.0, 64000.0],
        ),
        (
            "out of the block",
            cuboid([30.0; 3], [50.0; 3], true),
            cuboid([35.0, 35.0, 20.0], [45.0; 3], true),
            [9000.0, 62750.0, 1250.0, 71750.0],
        ),
    ];
    let mut wrong = Vec::new();
    for (name, a, b, want) in cases {
        for soup in [[a.clone(), b.clone()].concat(), [b, a].concat()] {
            let tool = weld(&soup, Weld::Exact, &doc).unwrap();
            let facets = faceted(&tool, fit, &mut PlainCx::new().cx(&doc)).map(|f| f.made.body);
            let ops = [BooleanOp::Subtract, BooleanOp::Intersect, BooleanOp::Union];
            let made = ops.map(|op| {
                mesh_boolean(&block, &tool, op, fit, &mut PlainCx::new().cx(&doc))
                    .map(|r| r.done.body)
            });
            for (i, (body, want)) in [facets].into_iter().chain(made).zip(want).enumerate() {
                let got = body.map(|b| {
                    let full = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full);
                    (volume_of(&b), full.unwrap().list)
                });
                if !matches!(&got, Ok((v, list)) if (v - want).abs() < 1e-6 && list.is_empty()) {
                    wrong.push((name, i, want, got));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}
