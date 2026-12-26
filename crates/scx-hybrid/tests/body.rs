// Written for solidcorex. Apache-2.0.
//! Independent volume, sign, topology and allowance checks.
use scx_brep::{Brep, Document, op::PlainCx};
use scx_field::{Aabb, Error, Field, Graph, Node, Sphere, Vec3};
use scx_field_mesh::{Settings, mesh_with_bounds_and_budget};
use scx_hybrid::{
    Registry, Solid,
    body::{BodyError, fit_bounded, fit_preview},
    native::BrepSolid,
};
use scx_mesh::{Fit, Form};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::Point3,
};

fn leaf(node: Node) -> Result<Solid, Error> {
    Solid::from_graph(Graph {
        nodes: vec![node],
        root: 0,
    })
}

fn block(half: Vec3) -> Result<Solid, Error> {
    leaf(Node::Box {
        center: [0.; 3],
        half,
    })
}

fn inside(body: &Brep, p: Vec3) -> Option<bool> {
    let class = scx_bodyq::classify_point(
        body,
        Point3::from(p),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .ok()?;
    if let scx_bodyq::PointClass::In(id) = class {
        return Some(body.region(id)?.is_solid());
    }
    None
}

fn domain() -> Aabb {
    Aabb {
        min: [-1.5; 3],
        max: [1.5; 3],
    }
}
fn settings(tolerance: f64) -> Settings {
    Settings {
        tolerance,
        max_cells: 20_000,
    }
}
fn fit() -> Fit {
    Fit {
        deviation: Length::from_mm(0.01),
    }
}

#[test]
fn cylinder_oracle_through_stock_and_back() -> Result<(), BodyError> {
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(5_000_000);
    let mut reg = Registry::new();
    let tool = scx_make::cylinder(
        &Frame::WORLD,
        Length::from_mm(1.),
        Length::from_mm(8.),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| BodyError::Make(0, Box::new(e)))?
    .body;
    let cutter = reg.insert_brep(77, 1, BrepSolid::metered_only(tool.clone())?)?;
    let stock = leaf(Node::Box {
        center: [0., 0., 4.],
        half: [3., 3., 2.],
    })?;
    let design = stock.difference(cutter)?;
    let design = Solid::reopen(&design.graph().to_bytes()?)?;
    let made = design.native_body(&reg, &doc, &mut budget, &stop)?;
    assert_eq!(made.operations.len(), 1);
    let body = made.checked.body();
    let volume = made.checked.volume();
    let target = 144. - 4. * std::f64::consts::PI;
    assert!(volume.lo <= target && volume.hi >= target);
    assert_eq!(body.faces().len(), 7);
    println!(
        "bore faces={} edges={} volume={volume:?} work={}",
        body.faces().len(),
        body.edges().len(),
        budget.used()
    );
    let back = reg.insert_brep(78, 1, BrepSolid::metered_only(body.clone())?)?;
    for (p, want) in [
        ([0.1, 0.2, 4.], false),
        ([1.5, 0.2, 4.], true),
        ([3.5, 0., 4.], false),
        ([2., 0., 6.5], false),
    ] {
        assert_eq!(inside(body, p), Some(want));
        for field in [&design, &back] {
            let value = field.bind(&reg)?.sample_with(p, &mut budget, &stop)?;
            assert_eq!(value < 0., want);
        }
    }
    // The bore seam can have an undecided closest point. Membership still agrees.
    for (p, want) in [([0.1, 0., 4.], false), ([1.5, 0., 4.], true)] {
        assert_eq!(inside(body, p), Some(want));
        match back.bind(&reg)?.sample_with(p, &mut budget, &stop) {
            Ok(value) => assert_eq!(value < 0., want),
            Err(Error::Unknown) => (),
            Err(e) => return Err(e.into()),
        }
    }
    let coarse = scx_num::units::Resolution::new(Length::from_mm(0.01)).ok_or(Error::Defect)?;
    assert!(matches!(
        design.native_body(&reg, &Document::with_resolution(coarse), &mut budget, &stop),
        Err(BodyError::Field(Error::Refused))
    ));
    reg.insert_brep(77, 2, BrepSolid::metered_only(tool.clone())?)?;
    reg.insert(80, 1, BrepSolid::metered_only(tool)?, 0.1)?;
    let expanded = leaf(Node::External {
        id: 80,
        revision: 1,
    })?;
    assert!(matches!(
        expanded.native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Unsupported))
    ));
    assert!(matches!(
        design.native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Missing))
    ));
    Ok(())
}

#[test]
fn a_failed_boolean_retains_the_work_spent() -> Result<(), BodyError> {
    let a = block([1.; 3])?;
    let b = leaf(Node::Box {
        center: [2. - Document::default().resolution().zone().mm(), 0., 0.],
        half: [1.; 3],
    })?;
    let design = a.intersection(b)?;
    let mut budget = Budget::new(100_000);
    let stopped = design.native_body(
        &Registry::new(),
        &Document::default(),
        &mut budget,
        &Stop::new(),
    );
    assert!(matches!(stopped, Err(BodyError::Boolean(..))));
    // Merely visiting the three nodes and their instructions costs six.
    assert!(
        budget.used() > 6 && budget.used() < budget.limit(),
        "{}",
        budget.used()
    );
    Ok(())
}

#[test]
fn sphere_and_material_operations() -> Result<(), BodyError> {
    let reg = Registry::new();
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(5_000_000);
    let sphere = leaf(Node::Sphere {
        center: [1., 2., 3.],
        radius: 2.,
    })?;
    let made = sphere.native_body(&reg, &doc, &mut budget, &stop)?;
    assert_eq!(made.checked.body().faces().len(), 1);
    let volume = made.checked.volume();
    let target = 32. * std::f64::consts::PI / 3.;
    assert!(volume.lo <= target && volume.hi >= target);
    let a = block([2.; 3])?;
    let b = leaf(Node::Box {
        center: [2., 1., 1.],
        half: [1.5; 3],
    })?;
    for (design, v) in [
        (a.clone().union(b.clone())?, 64. + 27. - 1.5 * 2.5 * 2.5),
        (a.intersection(b)?, 1.5 * 2.5 * 2.5),
    ] {
        let made = design.native_body(&reg, &doc, &mut budget, &stop)?;
        let volume = made.checked.volume();
        assert!(volume.lo <= v && v <= volume.hi);
    }
    Ok(())
}

#[test]
fn explicit_refusals_and_dead_nodes() -> Result<(), BodyError> {
    let reg = Registry::new();
    let doc = Document::default();
    let stop = Stop::new();
    let value = Solid::from_graph(Graph {
        nodes: vec![
            Node::External {
                id: 8,
                revision: 99,
            },
            Node::Box {
                center: [0.; 3],
                half: [1.; 3],
            },
        ],
        root: 1,
    })?;
    let mut budget = Budget::new(100_000);
    value.native_body(&reg, &doc, &mut budget, &stop)?;
    let used = budget.used();
    assert!(used > 3);
    assert!(
        value
            .native_body(&reg, &doc, &mut Budget::new(used - 1), &stop)
            .is_err()
    );
    assert!(matches!(
        value
            .clone()
            .level(0.25)?
            .native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Unsupported))
    ));
    assert!(matches!(
        value.native_body(&reg, &doc, &mut Budget::new(0), &stop),
        Err(BodyError::Field(Error::Limit))
    ));
    stop.set();
    assert!(matches!(
        value.native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Cancelled))
    ));
    Ok(())
}

#[test]
fn fit_a_through_cut_and_refuse_broken_previews() -> Result<(), BodyError> {
    let mut budget = Budget::new(5_000_000);
    let stop = Stop::new();
    let reg = Registry::new();
    let doc = Document::default();
    let graph = block([1.1, 0.95, 0.88])?.difference(block([0.34, 0.34, 1.2])?)?;
    let mut mesh = graph
        .preview_with_budget(&reg, domain(), settings(1.44), &mut budget, &stop)
        .map_err(BodyError::Preview)?;
    let before = budget.used();
    let made = fit_preview(&mesh, fit(), &doc, &mut budget, &stop)?;
    let work = budget.used() - before;
    assert!(matches!(made.form, Form::Extrusion { .. }));
    assert_eq!(made.faces.len(), 10);
    assert!(made.deviation.mm() <= 0.01);
    println!(
        "through cut triangles={} faces={} fit={} mm work={work}",
        mesh.triangles.len(),
        made.faces.len(),
        made.deviation.mm()
    );
    assert_eq!(inside(made.checked.body(), [0., 0., 0.5]), Some(false));
    assert_eq!(inside(made.checked.body(), [0.65, 0., 0.]), Some(true));
    assert!(fit_preview(&mesh, fit(), &doc, &mut Budget::new(work - 1), &stop).is_err());
    let mut audit = Budget::unlimited();
    mesh.shell_orientations_with_budget(&mut audit, &stop)
        .map_err(BodyError::Preview)?;
    assert!(matches!(
        mesh.shell_orientations_with_budget(&mut Budget::new(audit.used() - 1), &stop),
        Err(scx_field_mesh::MeshError::Field(Error::Limit))
    ));
    let halted = Stop::new();
    halted.set();
    assert!(matches!(
        fit_preview(&mesh, fit(), &doc, &mut budget, &halted),
        Err(BodyError::Field(Error::Cancelled))
    ));
    mesh.unresolved.push(domain());
    assert!(fit_preview(&mesh, fit(), &doc, &mut budget, &stop).is_err());
    mesh.unresolved.clear();
    for tri in &mut mesh.triangles {
        tri.swap(1, 2);
    }
    assert!(fit_preview(&mesh, fit(), &doc, &mut budget, &stop).is_err());
    mesh.triangles.pop();
    assert!(fit_preview(&mesh, fit(), &doc, &mut budget, &stop).is_err());
    Ok(())
}

#[test]
fn a_closed_cube_can_fit_the_triangles_of_a_coarse_sphere() -> Result<(), BodyError> {
    let mut budget = Budget::new(1_000_000);
    let stop = Stop::new();
    let doc = Document::default();
    let sphere = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let source = mesh_with_bounds_and_budget(&sphere, domain(), settings(2.88), &mut budget, &stop)
        .map_err(BodyError::Preview)?;
    let made = fit_preview(source.mesh(), fit(), &doc, &mut budget, &stop)?;
    let p = [0.7; 3];
    assert!(sphere.sample(p)? > 0.);
    assert_eq!(inside(made.checked.body(), p), Some(true));
    assert!(made.deviation.mm() < 1e-8);
    assert!(matches!(
        fit_bounded(&source, fit().deviation, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Unknown))
    ));
    let loose = fit_bounded(&source, Length::from_mm(4.), &doc, &mut budget, &stop)?;
    assert!(loose.body_to_surface.mm() >= 0.7 && loose.body_to_surface.mm() <= 4.);
    assert!(loose.surface_to_body.mm() <= 4.);
    println!(
        "sphere mesh fit={} mm upper bounds={} / {} mm",
        made.deviation.mm(),
        loose.body_to_surface.mm(),
        loose.surface_to_body.mm()
    );
    Ok(())
}

fn cylinder(radius: f64, half: f64) -> Result<Solid, Error> {
    let mut b = scx_field::GraphBuilder::new();
    let [x, y, z] = b.coordinates()?;
    let rho = b.radial(x, y)?;
    let r = b.constant(radius)?;
    let disk = b.sub(rho, r)?;
    let key = b.extrude(disk, z, half)?;
    Solid::from_graph(b.finish(key)?)
}

#[test]
fn recognize_builder_formulas_without_sampling() -> Result<(), BodyError> {
    let reg = Registry::new();
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(1_000_000);
    let mut b = scx_field::GraphBuilder::new();
    let xyz = b.coordinates()?;
    let ring = b.torus(xyz, 3., 1.)?;
    let torus = Solid::from_graph(b.finish(ring)?)?;
    for (design, faces, yes, no) in [
        (torus, 1, [3., 0., 0.], [0.; 3]),
        (cylinder(1., 2.)?, 3, [0.1, 0.2, -1.], [0., 0., 2.5]),
    ] {
        let design = Solid::reopen(&design.graph().to_bytes()?)?;
        let made = design.native_body(&reg, &doc, &mut budget, &stop)?;
        assert_eq!(made.checked.body().faces().len(), faces);
        assert_eq!(inside(made.checked.body(), yes), Some(true));
        assert_eq!(inside(made.checked.body(), no), Some(false));
        assert!(made.operations.is_empty());
    }
    let mut bad = cylinder(1., 2.)?.graph().clone();
    let first = bad
        .nodes
        .iter_mut()
        .find(|n| **n == Node::Y)
        .ok_or(Error::Defect)?;
    *first = Node::X;
    assert!(matches!(
        Solid::from_graph(bad)?.native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Unsupported))
    ));
    Ok(())
}

#[test]
fn drill_a_fitted_scalar_field_with_an_analytic_tool() -> Result<(), BodyError> {
    let mut reg = Registry::new();
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(1_000_000);
    // max(|x|-1, |y|-0.8, |z|-0.6) uses only scalar nodes.
    let mut b = scx_field::GraphBuilder::new();
    let [x, y, z] = b.coordinates()?;
    let ax = b.abs(x)?;
    let width = b.constant(1.)?;
    let strip = b.sub(ax, width)?;
    let section = b.extrude(strip, y, 0.8)?;
    let root = b.extrude(section, z, 0.6)?;
    let design = Solid::from_graph(b.finish(root)?)?;
    assert!(matches!(
        design.native_body(&reg, &doc, &mut budget, &stop),
        Err(BodyError::Field(Error::Unsupported))
    ));
    let preview = design
        .preview_with_budget(&reg, domain(), settings(2.88), &mut budget, &stop)
        .map_err(BodyError::Preview)?;
    let fitted = fit_preview(&preview, fit(), &doc, &mut budget, &stop)?;
    let base = reg.insert_brep(1, 1, BrepSolid::metered_only(fitted.checked.into_body())?)?;
    let cut = base.difference(cylinder(0.25, 1.)?)?;
    let made = cut.native_body(&reg, &doc, &mut budget, &stop)?;
    let body = made.checked.body();
    assert_eq!(body.faces().len(), 7);
    assert!(body.edges().all(|e| e.fins().len() == 2));
    let walls = body
        .faces()
        .filter_map(|f| scx_bodyq::cylinder_face(body, f.id()).ok())
        .collect::<Vec<_>>();
    assert!(
        matches!(walls.as_slice(), [wall] if !wall.material_toward_axis && wall.radius.mm()==0.25)
    );
    assert_eq!(inside(body, [0.; 3]), Some(false));
    assert_eq!(inside(body, [0.4, 0., 0.]), Some(true));
    // Probe both sides of each fitted cap and the bore at independent points.
    let expected = design.difference(cylinder(0.25, 1.)?)?.bind(&reg)?;
    let mut probes = 0;
    for x in [-1.1, -0.9, -0.3, 0.1, 0.3, 0.9, 1.1] {
        for y in [-0.9, -0.7, -0.1, 0.1, 0.7, 0.9] {
            for z in [-0.7, -0.5, 0.0, 0.5, 0.7] {
                let p = [x, y, z];
                let value = expected.sample_with(p, &mut budget, &stop)?;
                assert!(value.abs() > 0.05);
                assert_eq!(inside(body, p), Some(value < 0.), "{p:?}");
                probes += 1;
            }
        }
    }
    assert_eq!(probes, 210);
    println!(
        "scalar stock triangles={} fit={} mm drilled faces={} edges={} work={}",
        preview.triangles.len(),
        fitted.deviation.mm(),
        body.faces().len(),
        body.edges().len(),
        budget.used()
    );
    Ok(())
}

#[test]
fn distant_box_corner_rounding_must_fit_the_document() -> Result<(), BodyError> {
    let doc = Document::default();
    let x = 1e12;
    assert!(x * f64::EPSILON > 4. * doc.resolution().zone().mm());
    let shape = leaf(Node::Box {
        center: [x, 0., 0.],
        half: [0.3, 1., 1.],
    })?;
    assert!(matches!(
        shape.native_body(
            &Registry::new(),
            &doc,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyError::Field(Error::Invalid))
    ));
    Ok(())
}
