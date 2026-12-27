// Written for solidcorex. Apache-2.0.
//! A bracket cut by a revisioned cylinder, in the local millimetre frame.
//! An optional fresh path receives the self-contained display graph only.
use scx_brep::{Document, op::PlainCx};
use scx_field::{Aabb, Error, Field, Graph, GraphBuilder, Node};
use scx_field_mesh::{Mesh, MeshError, Settings};
use scx_hybrid::{Registry, Solid, native::BrepSolid};
use scx_num::{
    budget::{Budget, Stop},
    fmath::{cos, hypot},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use std::io::Write;

const REFERENCE: u64 = 7;
const GAP: f64 = 0.25;
const STOCK: Node = Node::Box {
    center: [0.; 3],
    half: [16., 14., 5.],
};

fn mount(registry: &mut Registry, revision: u64, radius: f64) -> Result<Solid, Error> {
    let frame = Frame::from_axes(Point3::new(0., 0., -20.), Vec3::X, Vec3::Z)
        .map_err(|_| Error::Invalid)?;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(1_000_000);
    let cylinder = scx_make::cylinder(
        &frame,
        Length::from_mm(radius),
        Length::from_mm(40.),
        &mut plain.cx(&doc),
    )
    .map_err(|_| Error::Defect)?;
    registry.insert_brep(REFERENCE, revision, BrepSolid::metered_only(cylinder.body)?)
}

fn bracket(reference: Solid, registry: &Registry, gap: f64) -> Result<Solid, Error> {
    let stock = Solid::from_graph(Graph {
        nodes: vec![STOCK],
        root: 0,
    })?;
    stock.difference(reference.offset_in(registry, gap)?)
}

// The caps of the reference are at least 15 mm beyond the stock.
// The display graph can therefore use an infinite bore for the same
// zero set here. It has no external reference or clearance evidence.
fn display_graph() -> Result<Graph, Error> {
    let mut b = GraphBuilder::new();
    let stock = b.push(STOCK)?;
    let x = b.x()?;
    let y = b.y()?;
    let radial = b.radial(x, y)?;
    let opening = b.constant(10.25)?;
    let bore = b.sub(radial, opening)?;
    let root = b.push(Node::Difference(stock, bore))?;
    b.finish(root)
}

#[allow(
    clippy::disallowed_types,
    reason = "The timer reports native CPU sample time without steering any computation."
)]
fn compare_display(solid: &Solid, registry: &Registry, display: &Graph) -> Result<(), Error> {
    let native = solid.bind(registry)?;
    let preview = scx_field_eval::Evaluator::new(display, None)?;
    let mut work = Budget::new(20_000_000);
    let stop = Stop::new();
    let axis = |i| (f64::from(i) - 127.5) * 0.15;
    let mut section = Vec::with_capacity(256 * 256);
    let start = std::time::Instant::now();
    for j in 0..256 {
        for i in 0..256 {
            let p = [axis(i), axis(j), 0.];
            section.push((p, native.sample_with(p, &mut work, &stop)?));
        }
    }
    let elapsed = start.elapsed();
    let mut inside = 0;
    let mut worst = 0_f64;
    for (p, a) in section {
        let b = preview.sample_with(p, &mut work, &stop)?;
        assert!(a * b > 0. && (a - b).abs() < 1e-10, "{p:?} {a} {b}");
        inside += usize::from(a < 0.);
        worst = worst.max((a - b).abs());
    }
    println!(
        "65,536 native CPU samples in {elapsed:?}, {inside} inside. Display signs agree, maximum absolute difference {worst:e} mm."
    );

    // Both world positions would collapse to the same f32. Localize in
    // f64 before packing, while the two inputs are still distinguishable.
    let origin = 8_388_608.;
    for (x, value) in [(10.125, 0.125), (10.375, -0.125)] {
        let world = origin + x;
        assert_eq!(world as f32, 8_388_618.);
        let local = f64::from((world - origin) as f32);
        let p = [local, 0., 0.];
        assert!((native.sample_with(p, &mut work, &stop)? - value).abs() < 1e-10);
        assert!((preview.sample_with(p, &mut work, &stop)? - value).abs() < 1e-10);
    }
    println!(
        "Local signs at 10.125 and 10.375 mm are positive and negative. At rounded world X = 8388618 mm the sign is ambiguous."
    );
    Ok(())
}

// The symbolic inequality alone is vacuous for an empty cut. On the +X
// ray, bracket the opening by two points with strict interval signs.
fn section(
    solid: &Solid,
    registry: &Registry,
    revision: u64,
    radius: f64,
    gap: f64,
) -> Result<(), Error> {
    assert_eq!(
        solid.clearance_lower_bound(registry, REFERENCE, revision)?,
        Some(gap)
    );
    let field = solid.bind(registry)?;
    let mut work = Budget::new(1_000_000);
    let stop = Stop::new();
    let at = |x| Aabb {
        min: [x, 0., 0.],
        max: [x, 0., 0.],
    };
    let opening = radius + gap;
    let margin = 0.0005;
    let bore = field.bounds_with(at(opening - margin), &mut work, &stop)?;
    let wall = field.bounds_with(at(opening + margin), &mut work, &stop)?;
    assert!(bore.lo > 0. && wall.hi < 0., "section {bore:?} {wall:?}");
    println!(
        "Revision {revision}, cylinder {radius:.2} mm, opening {opening:.2} mm, ideal gap {gap:.2} mm, strict signs at +/-{margin} mm"
    );
    Ok(())
}

const DOMAIN: Aabb = Aabb {
    min: [-18.5, -17., -7.],
    max: [18.5, 17., 7.],
};

fn settings(tolerance: f64) -> Settings {
    Settings {
        tolerance,
        max_cells: 100_000,
    }
}

// In this fixture the nearest segment of the z=0 section is on the
// bore. Include the interior of each chord in the minimum.
fn preview_radius(mesh: &Mesh) -> Result<f64, Error> {
    let vertex = |i: u32| mesh.vertices.get(i as usize).copied().ok_or(Error::Defect);
    let mut min = f64::INFINITY;
    for &[i, j, k] in &mesh.triangles {
        let [a, b, c] = [vertex(i)?, vertex(j)?, vertex(k)?];
        let mut first: Option<[f64; 2]> = None;
        for ([x, y, z], [u, v, w]) in [(a, b), (b, c), (c, a)] {
            if (z < 0.) == (w < 0.) {
                continue;
            }
            let t = z / (z - w);
            let hit = [x + t * (u - x), y + t * (v - y)];
            if let Some([px, py]) = first {
                let [dx, dy] = [hit[0] - px, hit[1] - py];
                let len2 = dx * dx + dy * dy;
                let s = if len2 > 0. {
                    (-(px * dx + py * dy) / len2).clamp(0., 1.)
                } else {
                    0.
                };
                min = min.min(hypot(px + s * dx, py + s * dy));
            }
            first = Some(hit);
        }
    }
    min.is_finite().then_some(min).ok_or(Error::Defect)
}

fn mesh_bracket(
    solid: &Solid,
    registry: &Registry,
    tolerance: f64,
    radius: f64,
    expected_gap: f64,
) -> Result<(), Error> {
    let mut budget = Budget::new(100_000_000);
    let mesh = solid
        .preview_with_budget(
            registry,
            DOMAIN,
            settings(tolerance),
            &mut budget,
            &Stop::new(),
        )
        .map_err(|err| match err {
            MeshError::Field(e) => e,
            _ => Error::Defect,
        })?;
    let gap = preview_radius(&mesh)? - radius;
    println!(
        "Preview leaf diagonal limit {tolerance} mm, {} triangles, {} unresolved, section gap {gap:.6} mm",
        mesh.triangles.len(),
        mesh.unresolved.len()
    );
    assert!(mesh.is_closed_preview());
    assert!((gap - expected_gap).abs() < 0.01);
    Ok(())
}

fn polygon_control() {
    for sides in [16, 32, 64, 71, 72] {
        let mid = 10.25 * cos(std::f64::consts::PI / f64::from(sides)) - 10.;
        println!("Regular {sides}-gon, vertex gap {GAP} mm, side midpoint {mid:.6} mm");
        assert_eq!(GAP - mid <= 0.01, sides >= 72);
    }
}

fn run() -> Result<Graph, Error> {
    let mut registry = Registry::new();
    let first = mount(&mut registry, 1, 10.)?;
    let original = bracket(first, &registry, GAP)?;
    let saved = Solid::reopen(&original.graph().to_bytes()?)?;
    assert_eq!(saved, original);
    let mut restored = Registry::new();
    assert!(matches!(saved.bind(&restored), Err(Error::Missing)));
    mount(&mut restored, 1, 10.)?;
    section(&saved, &restored, 1, 10., GAP)?;
    for tolerance in [3.5, 1.75] {
        mesh_bracket(&saved, &restored, tolerance, 10., GAP)?;
    }
    polygon_control();
    let display = display_graph()?;
    compare_display(&saved, &restored, &display)?;

    // Replacing the body invalidates the old graph, bound and preview.
    let edited = mount(&mut restored, 2, 10.10)?;
    assert!(matches!(saved.bind(&restored), Err(Error::Missing)));
    assert_eq!(
        saved.clearance_lower_bound(&restored, REFERENCE, 1),
        Err(Error::Missing)
    );
    assert!(matches!(
        saved.preview_with_budget(
            &restored,
            DOMAIN,
            settings(3.5),
            &mut Budget::new(100),
            &Stop::new()
        ),
        Err(MeshError::Field(Error::Missing))
    ));
    // Rebuilding the fixed opening changes the offset. Rebinding keeps
    // the saved offset and moves the opening outwards.
    println!("The old revision is rejected for binding, clearance and meshing.");
    let remaining = 10.25 - 10.10;
    let fixed = bracket(edited, &restored, remaining)?;
    section(&fixed, &restored, 2, 10.10, remaining)?;
    mesh_bracket(&fixed, &restored, 3.5, 10.10, remaining)?;
    let updated = saved.rebind(&restored, REFERENCE, 1, 2)?;
    section(&updated, &restored, 2, 10.10, GAP)?;
    mesh_bracket(&updated, &restored, 3.5, 10.10, GAP)?;

    // A shifted cut loses the common frame needed by the original proof.
    let shifted = updated.placed([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [1., 0., 0.])?;
    assert_eq!(
        shifted.clearance_lower_bound(&restored, REFERENCE, 2)?,
        None
    );
    Ok(display)
}

#[test]
fn bracket_survives_reopen_and_requires_fresh_clearance() -> Result<(), Error> {
    run().map(|_| ())
}

fn main() -> Result<(), String> {
    let mut args = std::env::args_os().skip(1);
    let output = args.next();
    if args.next().is_some() {
        return Err("expected one optional preview.scfg path".into());
    }
    let display = run().map_err(|e| format!("{e:?}"))?;
    if let Some(path) = output {
        let bytes = display.to_bytes().map_err(|e| format!("{e:?}"))?;
        std::fs::File::create_new(path)
            .and_then(|mut f| f.write_all(&bytes))
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}
