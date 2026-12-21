// Written for solidcorex. Apache-2.0.
use scx_brep::{Document, op::PlainCx};
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    units::{Length, Resolution},
};
use scx_tess::{TessSpec, tessellate};

mod mount;
mod native;
use scx_field::{Aabb, Graph};
use scx_field_eval::Evaluator;
use scx_field_mesh::Settings;
use std::{fs, io::Write};
fn main() {
    let text = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    let ex = scx_p21::parse(&text).unwrap();
    let mut result = scx_step::import(
        &ex.exchange,
        &scx_step::ReadOptions::default(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert!(
        result.read.skipped.is_empty() && result.unbuilt.is_empty(),
        "{:?} {:?}",
        result.read.skipped,
        result.unbuilt
    );
    assert_eq!(result.built.len(), 1);
    let part = result.built.pop().unwrap();
    assert_eq!(part.entity, native::CASE);
    assert_eq!(part.kind, scx_step::SolidOrSheet::Solid);
    assert!(part.findings.is_proved(), "{:?}", part.findings);
    let spec = TessSpec::new(Length::from_mm(0.03), Resolution::DEFAULT).unwrap();
    let mesh = tessellate(&part.body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let radius = part
        .body
        .faces()
        .filter_map(|f| match f.surface() {
            scx_surface::Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        })
        .max_by(f64::total_cmp)
        .unwrap();
    assert!((radius - 4.25).abs() < 1e-8, "unexpected motor case radius");
    let source = BrepSolid::new(part.body, 1_000_000).unwrap();
    let gap = std::env::args()
        .nth(2)
        .unwrap_or_else(|| "0.25".to_owned())
        .parse::<f64>()
        .unwrap();
    assert!(
        (0.25..=1.).contains(&gap),
        "expected clearance between 0.25 and 1 mm"
    );
    let graph = mount::mount(radius, gap).unwrap();
    fs::write("target/saddle.field", graph.to_bytes().unwrap()).unwrap();
    let reopened = Graph::from_bytes(&fs::read("target/saddle.field").unwrap()).unwrap();
    assert_eq!(graph, reopened);
    let refs = mount::bind(radius, gap).unwrap();
    let field = Evaluator::new(&reopened, Some(&refs)).unwrap();
    native::check(source, &field, radius, gap).expect("native STEP and field checks");
    println!(
        "45 interface samples and direct native point, box and revision checks passed at {gap} mm"
    );
    // Asymmetric Z and off-grid Y margins keep stock planes off octree vertices.
    let bounds = Aabb {
        min: [-9.4, mount::Y - 3.17, -6.7],
        max: [9.4, mount::Y + 3.17, 0.4],
    };
    let saddle = scx_field_mesh::mesh(
        &field,
        bounds,
        Settings {
            tolerance: 0.4,
            max_cells: 500_000,
        },
    )
    .unwrap();
    assert!(!saddle.triangles.is_empty());
    mount::check_revision(&reopened, refs, radius, gap).unwrap();
    let points = mesh
        .positions
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let closed = saddle.is_closed_preview();
    println!("Closed preview: {closed}");
    if gap == 0.25 {
        assert!(closed, "expected closed default preview");
    }
    let message = format!(
        "{gap} mm gap · {} unresolved cells · Preview",
        saddle.unresolved.len()
    );
    println!(
        "{} STEP triangles, {} implicit triangles. {message}",
        mesh.triangles.len(),
        saddle.triangles.len()
    );
    let mut page = std::io::BufWriter::new(fs::File::create("target/motor.html").unwrap());
    writeln!(page, "{}", include_str!("view.html")).unwrap();
    writeln!(
        page,
        "add({points:?},{:?},[0.38,0.9,0.85]);",
        mesh.triangles
    )
    .unwrap();
    writeln!(
        page,
        "add({:?},{:?},[1,0.65,0.34]);",
        saddle.vertices, saddle.triangles
    )
    .unwrap();
    writeln!(
        page,
        "const caption='{message}';info.textContent=caption;resize();</script>"
    )
    .unwrap();
    page.flush().unwrap();
}
