// Written for solidcorex. Apache-2.0.
//! #3485: moving just the through wall can leave the right volume and a closed body.

use super::*;
use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{PointClass, classify_point, cylinder_extent};
use scx_brep::RegionId;
use scx_local::{Motion, delete_faces, move_faces};
use scx_p21::protocol::{Protocol, of_exchange};
use scx_surface::{Surface, blend::Section};

const OTHERS: [(f64, f64); 3] = [(25.0, 25.0), (25.0, 55.0), (95.0, 55.0)];
const HOLE: f64 = (16.0 * 100.0 + 4.0 * 144.0) * PI;
// The two quarter rounds take two square strips less two quarter cylinders.
const VOLUME: f64 = 120.0 * 80.0 * 20.0 - 2.0 * 80.0 * 9.0 * (1.0 - PI / 4.0) - 4.0 * HOLE;

fn plate() -> Brep {
    let b = block([0.0; 3], [120.0, 80.0, 20.0]);
    let asks = [0.0, 120.0].map(|x| {
        let edge = b
            .edges()
            .find(|e| {
                e.ends().iter().all(|&v| {
                    let p = b.vertex(v).unwrap().point();
                    p.x == x && p.z == 20.0
                })
            })
            .unwrap();
        BlendAsk {
            edges: vec![edge.id()],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        }
    });
    let mut b = run(|cx| blend(&b, &asks, cx)).unwrap().done.body;
    for (x, y) in OTHERS.into_iter().chain([(95.0, 25.0)]) {
        for (r, z) in [(10.0, -1.0), (12.0, 16.0)] {
            let tool = run(|cx| scx_make::cylinder(&at([x, y, z]), mm(r), mm(22.0 - z), cx))
                .unwrap()
                .body;
            b = run(|cx| boolean(&b, &tool, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
        }
    }
    b
}

fn exchanged(b: &Brep, stage: &str) -> Brep {
    eprintln!("{stage}: AP242 round trip");
    let (ex, read) = round_trip(b, "Plate");
    assert!(matches!(
        of_exchange(&ex).protocol,
        Protocol::Ap242(Some(_))
    ));
    read
}

fn near(x: f64, expected: f64) -> bool {
    (x - expected).abs() < 1e-7
}

fn area(b: &Brep, faces: &[FaceId]) -> f64 {
    faces
        .iter()
        .map(|&id| {
            run(|cx| {
                scx_mass::face_area(
                    b.face(id).unwrap(),
                    RelAccuracy::new(1e-9).unwrap(),
                    cx.scratch,
                    &mut cx.budget(),
                    cx.stop,
                )
                .unwrap()
                .value
            })
        })
        .sum()
}

// A seam can divide a wall. Check the whole area, and the two ends of each strip.
fn wall(b: &Brep, x: f64, y: f64, r: f64, bottom: f64, top: f64) -> Vec<FaceId> {
    let mut ids = Vec::new();
    for f in b.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let o = c.frame().origin();
        if !near(o.x, x) || !near(o.y, y) || !near(c.radius().mm(), r) {
            continue;
        }
        let extent = cylinder_extent(b, f.id(), mm(1e-8)).unwrap();
        let cylinder = extent.cylinder;
        assert!(!cylinder.material_toward_axis);
        assert!(near(cylinder.axis.x, 0.0) && near(cylinder.axis.y, 0.0));
        let [a, z] = extent
            .range
            .map(|h| cylinder.axis_point.z + h.mm() * cylinder.axis.z);
        close(a.min(z), bottom, 1e-8);
        close(a.max(z), top, 1e-8);
        ids.push(f.id());
    }
    assert!(!ids.is_empty(), "missing wall at ({x}, {y}), radius {r}");
    close(area(b, &ids), TAU * r * (top - bottom), 1e-8);
    ids
}

fn hole(b: &Brep, x: f64, y: f64) -> Vec<FaceId> {
    let lower = wall(b, x, y, 10.0, 0.0, 16.0);
    let upper = wall(b, x, y, 12.0, 16.0, 20.0);
    // The four shoulders are coplanar. Pick this one by its neighbours, not
    // by the origin the STEP reader gave the plane.
    let mut shoulder = Vec::new();
    for f in b.faces() {
        let Surface::Plane(p) = f.surface() else {
            continue;
        };
        if !near(p.frame().origin().z, 16.0) || !near(p.frame().z().z.abs(), 1.0) {
            continue;
        }
        let touches = |ids: &[FaceId]| {
            f.uses()
                .any(|u| u.edge().fins().any(|fin| ids.contains(&fin.face)))
        };
        if touches(&lower) {
            assert!(touches(&upper), "detached counterbore at ({x}, {y})");
            shoulder.push(f.id());
        }
    }
    close(area(b, &shoulder), (144.0 - 100.0) * PI, 1e-8);
    lower.into_iter().chain(upper).chain(shoulder).collect()
}

fn rounds(b: &Brep) {
    for x in [3.0, 117.0] {
        let ids: Vec<_> = b
            .faces()
            .filter_map(|f| {
                let Surface::Cylinder(c) = f.surface() else {
                    return None;
                };
                let o = c.frame().origin();
                (near(o.x, x)
                    && near(o.z, 17.0)
                    && near(c.radius().mm(), 3.0)
                    && near(c.frame().z().y.abs(), 1.0))
                .then_some(f.id())
            })
            .collect();
        close(area(b, &ids), TAU * 3.0 * 80.0 / 4.0, 1e-8);
    }
}

#[derive(Debug, Clone, Copy)]
enum State {
    Imported,
    Moved,
    Healed,
}

fn check(b: &Brep, state: State) -> Vec<FaceId> {
    let findings = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(findings.is_clean(), "{state:?}: {findings:?}");
    let (volume, _, first) = measure(b);
    eprintln!(
        "{state:?}: volume {volume:.9}, centroid x {:.9}",
        first[0] / volume
    );
    let (v, centre, material) = match state {
        State::Imported => (VOLUME, 60.0, [false, false, true, true]),
        State::Moved => (
            VOLUME,
            60.0 - 8.0 * HOLE / VOLUME,
            [true, true, false, false],
        ),
        State::Healed => (
            VOLUME + HOLE,
            (60.0 * VOLUME + 95.0 * HOLE) / (VOLUME + HOLE),
            [true; 4],
        ),
    };
    close(volume, v, 1e-10);
    close(first[0] / volume, centre, 1e-9);
    for ((x, z), solid) in [(86.0, 8.0), (84.0, 18.0), (112.0, 8.0), (114.0, 18.0)]
        .into_iter()
        .zip(material)
    {
        let p = Point3::new(x, 25.0, z);
        let class = run(|cx| classify_point(b, p, &mut cx.budget(), cx.stop)).unwrap();
        let PointClass::In(region) = class else {
            panic!("{state:?}: boundary at {p:?}")
        };
        assert_eq!(region != RegionId::OUTSIDE, solid, "{state:?} at {p:?}");
    }
    rounds(b);
    let others = OTHERS.map(|(x, y)| hole(b, x, y));
    match state {
        State::Imported => hole(b, 95.0, 25.0),
        State::Moved => hole(b, 103.0, 25.0),
        State::Healed => {
            // The outside contour and only the other three openings on each lid.
            for z in [0.0, 20.0] {
                let lid = b.face(pmi::plane(b, 2, z)).unwrap();
                assert_eq!(lid.loops().len(), 4, "loops at z = {z}");
                for ids in &others {
                    assert!(
                        lid.loops().skip(1).any(|l| {
                            l.uses()
                                .all(|u| u.edge().fins().any(|fin| ids.contains(&fin.face)))
                        }),
                        "missing rim at z = {z} for {ids:?}"
                    );
                }
            }
            Vec::new()
        }
    }
}

fn imported() -> (Brep, Vec<FaceId>) {
    let b = exchanged(&plate(), "input");
    let faces = check(&b, State::Imported);
    (b, faces)
}

#[test]
fn move_the_complete_counterbore_after_import() {
    let (b, faces) = imported();
    let by = Motion::Translate(Vec3::new(8.0, 0.0, 0.0));
    let moved = run(|cx| move_faces(&b, &faces, by, cx))
        .unwrap_or_else(|e| panic!("move_faces after import refused {faces:?}: {e:?}"))
        .body;
    check(&moved, State::Moved);
    check(&exchanged(&moved, "after move"), State::Moved);
}

#[test]
fn heal_the_complete_counterbore_after_import() {
    let (b, faces) = imported();
    let healed = run(|cx| delete_faces(&b, &faces, cx))
        .unwrap_or_else(|e| panic!("delete_faces after import refused {faces:?}: {e:?}"))
        .body;
    check(&healed, State::Healed);
    check(&exchanged(&healed, "after heal"), State::Healed);
}
