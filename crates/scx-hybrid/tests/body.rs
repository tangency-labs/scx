// Written for solidcorex. Apache-2.0.
//! Independent volume, sign, topology and allowance checks.
use scx_brep::{Brep, Document, op::PlainCx};
use scx_field::{Aabb, Error, Field, Graph, GraphBuilder, Id, Node, Sphere, Vec3};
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
    // A ring and a block overlap by half the resolution, deepest on the block's edge. What
    // joins them is thinner than the resolution and runs on past that edge, so their union
    // is refused.
    let (doc, stop) = (Document::default(), Stop::new());
    let mut formula = GraphBuilder::new();
    let xyz = formula.coordinates()?;
    let key = formula.torus(xyz, 4., 1.5)?;
    let ring = Solid::from_graph(formula.finish(key)?)?;
    let mut reg = Registry::new();
    let ring = ring.native_body(&reg, &doc, &mut Budget::new(100_000), &stop)?;
    let a = reg.insert_brep(1, 1, BrepSolid::metered_only(ring.checked.into_body())?)?;
    let b = leaf(Node::Box {
        center: [6.5 - 0.5 * doc.resolution().zone().mm(), 1., 0.],
        half: [1.; 3],
    })?;
    let design = a.union(b)?;
    let mut budget = Budget::new(100_000);
    let stopped = design.native_body(&reg, &doc, &mut budget, &stop);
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
    let mut b = GraphBuilder::new();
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
    let mut b = GraphBuilder::new();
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

/// `sqrt(a a + b b) - size` over the nodes `a` and `b`.
fn ring(b: &mut GraphBuilder, [p, q]: [Id; 2], size: f64) -> Result<Id, Error> {
    let (p, q) = (b.mul(p, p)?, b.mul(q, q)?);
    let sum = b.add(p, q)?;
    let (root, size) = (b.sqrt(sum)?, b.constant(size)?);
    b.sub(root, size)
}

/// `|k| - half`.
fn slab(b: &mut GraphBuilder, k: Id, half: f64) -> Result<Id, Error> {
    let (abs, half) = (b.abs(k)?, b.constant(half)?);
    b.sub(abs, half)
}

/// A formula one step off a cylinder's or a torus' is another shape, or none: it is refused,
/// alone and as an operand, and never made as the shape it is near. Each case is the accepted
/// formula with one thing changed.
#[test]
fn formulas_near_a_cylinder_or_a_torus_are_refused() -> Result<(), BodyError> {
    type Make = fn(&mut GraphBuilder) -> Result<Id, Error>;
    fn drum(b: &mut GraphBuilder, p: Id, q: Id, k: Id, r: f64, h: f64) -> Result<Id, Error> {
        let (disk, slab) = (ring(b, [p, q], r)?, slab(b, k, h)?);
        b.intersection(disk, slab)
    }
    fn tube(b: &mut GraphBuilder, p: Id, q: Id, k: Id, r: f64, s: f64) -> Result<Id, Error> {
        let circle = ring(b, [p, q], r)?;
        ring(b, [circle, k], s)
    }
    // its sizes: a point on the face, and the way out of it, across and along the axis
    type Sides = &'static [([f64; 3], [f64; 3])];
    let made: [(&str, usize, Make, Sides); 3] = [
        (
            "cylinder",
            3,
            |b| {
                let [x, y, z] = b.coordinates()?;
                drum(b, x, y, z, 1., 2.)
            },
            &[([1., 0., 0.], [1., 0., 0.]), ([0., 0., 2.], [0., 0., 1.])],
        ),
        (
            "torus",
            1,
            |b| {
                let [x, y, z] = b.coordinates()?;
                tube(b, x, y, z, 3., 1.)
            },
            &[
                ([4., 0., 0.], [1., 0., 0.]),
                ([0., 2., 0.], [0., -1., 0.]),
                ([-3., 0., 1.], [0., 0., 1.]),
            ],
        ),
        (
            "torus, all but closed at its axis",
            1,
            |b| {
                let [x, y, z] = b.coordinates()?;
                tube(b, x, y, z, 1., 0.99)
            },
            &[
                ([1.99, 0., 0.], [1., 0., 0.]),
                ([0., 0.01, 0.], [0., -1., 0.]),
                ([-1., 0., 0.99], [0., 0., 1.]),
            ],
        ),
    ];
    let refused: [(&str, Make); 26] = [
        ("cylinder: slab on x", |b| {
            let [x, y, _] = b.coordinates()?;
            drum(b, x, y, x, 1., 2.)
        }),
        ("cylinder: slab on y", |b| {
            let [x, y, _] = b.coordinates()?;
            drum(b, x, y, y, 1., 2.)
        }),
        ("cylinder: about x", |b| {
            let [x, y, z] = b.coordinates()?;
            drum(b, y, z, x, 1., 2.)
        }),
        ("cylinder: circle in x and z", |b| {
            let [x, _, z] = b.coordinates()?;
            drum(b, x, z, z, 1., 2.)
        }),
        ("cylinder: one coordinate twice", |b| {
            let [_, y, z] = b.coordinates()?;
            drum(b, y, y, z, 1., 2.)
        }),
        ("cylinder: x stretched", |b| {
            let [x, y, z] = b.coordinates()?;
            let two = b.constant(2.)?;
            let wide = b.mul(x, two)?;
            drum(b, wide, y, z, 1., 2.)
        }),
        ("cylinder: x moved", |b| {
            let [x, y, z] = b.coordinates()?;
            let one = b.constant(1.)?;
            let moved = b.sub(x, one)?;
            drum(b, moved, y, z, 1., 2.)
        }),
        ("cylinder: z moved", |b| {
            let [x, y, z] = b.coordinates()?;
            let one = b.constant(1.)?;
            let moved = b.sub(z, one)?;
            drum(b, x, y, moved, 1., 2.)
        }),
        ("cylinder: radius below nought", |b| {
            let [x, y, z] = b.coordinates()?;
            drum(b, x, y, z, -1., 2.)
        }),
        ("cylinder: radius nought", |b| {
            let [x, y, z] = b.coordinates()?;
            drum(b, x, y, z, 0., 2.)
        }),
        ("cylinder: height below nought", |b| {
            let [x, y, z] = b.coordinates()?;
            drum(b, x, y, z, 1., -2.)
        }),
        ("cylinder: height nought", |b| {
            let [x, y, z] = b.coordinates()?;
            drum(b, x, y, z, 1., 0.)
        }),
        ("cylinder: a product for a square", |b| {
            let [x, y, z] = b.coordinates()?;
            let (xy, yy) = (b.mul(x, y)?, b.mul(y, y)?);
            let sum = b.add(xy, yy)?;
            let (root, one) = (b.sqrt(sum)?, b.constant(1.)?);
            let (disk, slab) = (b.sub(root, one)?, slab(b, z, 2.)?);
            b.intersection(disk, slab)
        }),
        ("cylinder: a product for a square, turned", |b| {
            let [x, y, z] = b.coordinates()?;
            let (xy, yy) = (b.mul(y, x)?, b.mul(y, y)?);
            let sum = b.add(xy, yy)?;
            let (root, one) = (b.sqrt(sum)?, b.constant(1.)?);
            let (disk, slab) = (b.sub(root, one)?, slab(b, z, 2.)?);
            b.intersection(disk, slab)
        }),
        ("cylinder: a difference of squares", |b| {
            let [x, y, z] = b.coordinates()?;
            let (xx, yy) = (b.mul(x, x)?, b.mul(y, y)?);
            let sum = b.sub(xx, yy)?;
            let (root, one) = (b.sqrt(sum)?, b.constant(1.)?);
            let (disk, slab) = (b.sub(root, one)?, slab(b, z, 2.)?);
            b.intersection(disk, slab)
        }),
        ("cylinder: no root", |b| {
            let [x, y, z] = b.coordinates()?;
            let (xx, yy) = (b.mul(x, x)?, b.mul(y, y)?);
            let (sum, one) = (b.add(xx, yy)?, b.constant(1.)?);
            let (disk, slab) = (b.sub(sum, one)?, slab(b, z, 2.)?);
            b.intersection(disk, slab)
        }),
        ("cylinder: a half space for a slab", |b| {
            let [x, y, z] = b.coordinates()?;
            let (disk, two) = (ring(b, [x, y], 1.)?, b.constant(2.)?);
            let below = b.sub(z, two)?;
            b.intersection(disk, below)
        }),
        ("cylinder: joined to its slab", |b| {
            let [x, y, z] = b.coordinates()?;
            let (disk, slab) = (ring(b, [x, y], 1.)?, slab(b, z, 2.)?);
            b.union(disk, slab)
        }),
        ("a circle without a slab", |b| {
            let [x, y, _] = b.coordinates()?;
            ring(b, [x, y], 1.)
        }),
        ("torus: as wide as its ring", |b| {
            let [x, y, z] = b.coordinates()?;
            tube(b, x, y, z, 3., 3.)
        }),
        ("torus: wider than its ring", |b| {
            let [x, y, z] = b.coordinates()?;
            tube(b, x, y, z, 1., 3.)
        }),
        ("torus: ring below nought", |b| {
            let [x, y, z] = b.coordinates()?;
            tube(b, x, y, z, -3., 1.)
        }),
        ("torus: tube below nought", |b| {
            let [x, y, z] = b.coordinates()?;
            tube(b, x, y, z, 3., -1.)
        }),
        ("torus: x for z", |b| {
            let [x, y, _] = b.coordinates()?;
            tube(b, x, y, x, 3., 1.)
        }),
        ("torus: about y", |b| {
            let [x, y, z] = b.coordinates()?;
            tube(b, z, x, y, 3., 1.)
        }),
        ("torus: z moved", |b| {
            let [x, y, z] = b.coordinates()?;
            let one = b.constant(1.)?;
            let moved = b.add(z, one)?;
            tube(b, x, y, moved, 3., 1.)
        }),
    ];
    let (reg, doc, stop) = (Registry::new(), Document::default(), Stop::new());
    let mut budget = Budget::new(10_000_000);
    let build = |make: Make| -> Result<Solid, Error> {
        let mut b = GraphBuilder::new();
        let root = make(&mut b)?;
        Solid::from_graph(b.finish(root)?)
    };
    for (name, faces, make, sides) in made {
        let body = build(make)?.native_body(&reg, &doc, &mut budget, &stop)?;
        assert_eq!(body.checked.body().faces().len(), faces, "{name}");
        // 0.005 inside and outside each of its faces, a smaller error passes; of the cylinder's caps
        // the one at +2 alone
        let gap = 0.005;
        for (at, out) in sides {
            for (by, solid) in [(-gap, true), (gap, false)] {
                let p: Vec3 = core::array::from_fn(|k| at[k] + by * out[k]);
                let got = inside(body.checked.body(), p);
                assert_eq!(got, Some(solid), "{name} at {p:?}");
            }
        }
    }
    for (name, make) in refused {
        let near = build(make)?;
        // far from the bounded shapes (an endless cylinder along x still meets it), so that the formula
        // is what is left to refuse
        let far = leaf(Node::Sphere {
            center: [20., 0., 0.],
            radius: 1.,
        })?;
        for design in [
            near.clone(),
            far.clone().union(near.clone())?,
            near.union(far)?,
        ] {
            let got = design.native_body(&reg, &doc, &mut budget, &stop);
            assert!(
                matches!(got, Err(BodyError::Field(Error::Unsupported))),
                "{name}: {got:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn drill_a_fitted_scalar_field_with_an_analytic_tool() -> Result<(), BodyError> {
    let mut reg = Registry::new();
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(1_000_000);
    // max(|x|-1, |y|-0.8, |z|-0.6) uses only scalar nodes.
    let mut b = GraphBuilder::new();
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
