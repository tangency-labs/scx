// Written for solidcorex. Apache-2.0.
//! Emit a STEP flange only after reimport and membership checks.
//! Pass a new file path as the first argument. With none, just verify.
use scx_brep::{Document, op::PlainCx};
use scx_field::{Error, Field, GraphBuilder};
use scx_field_eval::Answer;
use scx_hybrid::{Registry, Solid, native::BrepSolid};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::io::Write;

fn cylinder(radius: f64, half: f64) -> Result<Solid, Error> {
    let mut b = GraphBuilder::new();
    let [x, y, z] = b.coordinates()?;
    let radial = b.radial(x, y)?;
    let r = b.constant(radius)?;
    let disk = b.sub(radial, r)?;
    let root = b.extrude(disk, z, half)?;
    Solid::from_graph(b.finish(root)?)
}

fn main() -> Result<(), String> {
    let doc = Document::default();
    let stop = Stop::new();
    let mut budget = Budget::new(10_000_000);
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let mut registry = Registry::new();
    let field = |e: Error| format!("field operation failed with {e:?}");
    let mut shape = cylinder(28., 4.)
        .map_err(field)?
        .union(cylinder(15., 9.).map_err(field)?)
        .map_err(field)?
        .difference(cylinder(8., 12.).map_err(field)?)
        .map_err(field)?;
    let bolts = [(15., 15.), (-15., 15.), (-15., -15.), (15., -15.)];
    for (id, (x, y)) in (1_u64..).zip(bolts) {
        let frame = Frame::from_axes(Point3::new(x, y, -6.), Vec3::X, Vec3::Z)
            .map_err(|e| format!("{e:?}"))?;
        let tool = scx_make::cylinder(&frame, Length::from_mm(2.5), Length::from_mm(12.), &mut cx)
            .map_err(|e| format!("{e:?}"))?;
        let cutter = registry
            .insert_brep(id, 1, BrepSolid::metered_only(tool.body).map_err(field)?)
            .map_err(field)?;
        shape = shape.difference(cutter).map_err(field)?;
    }
    let saved = shape.graph().to_bytes().map_err(field)?;
    let shape = Solid::reopen(&saved).map_err(field)?;
    let native = shape
        .native_body(&registry, &doc, &mut budget, &stop)
        .map_err(|e| format!("{e:?}"))?;
    let name = "SCX field flange";
    let written = write_bodies(
        name,
        &[Body::new(name, native.checked.body())],
        &WriteOptions::default(),
        &mut cx,
    )
    .map_err(|e| format!("{e:?}"))?;
    let text = written.into_parts().0.text;
    let ex = scx_p21::parse(&text)
        .map_err(|e| format!("{e:?}"))?
        .exchange;
    let imported = scx_step::import(&ex, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|e| format!("{e:?}"))?;
    let [part] = imported.built.as_slice() else {
        return Err("Expected a single STEP body".into());
    };
    if !imported.unbuilt.is_empty() || !part.findings.is_clean() {
        return Err(format!("STEP check failed with {:?}", part.findings));
    }
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut budget,
    )
    .map_err(|e| format!("{e:?}"))?;
    let body = checked.body();
    let rebound = registry
        .insert_brep(10, 1, BrepSolid::metered_only(body.clone()).map_err(field)?)
        .map_err(field)?;
    let source = shape.bind(&registry).map_err(field)?;
    let reopened = rebound.bind(&registry).map_err(field)?;
    let mut points = vec![
        ([0.25, 0.1, 0.], false),
        ([10., 1., 7.], true),
        ([18., 2., 7.], false),
        ([18., 2., 0.], true),
        ([29., 1., 0.], false),
    ];
    for (x, y) in bolts {
        points.push(([x + 0.3, y + 0.4, 0.], false));
        points.push(([x + 3., y + 0.4, 0.], true));
    }
    // Some signed distances can be undecided even where the kernel can
    // classify membership. Keep those probes and check the others in order.
    let probes: Vec<_> = points.iter().map(|&(p, _)| Point3::from(p)).collect();
    let samples = reopened
        .values_at(&probes, &mut budget, &stop)
        .map_err(|e| e.to_string())?;
    let mut distances = 0;
    for (&(p, want), distance) in points.iter().zip(samples) {
        let sample = source.sample_with(p, &mut budget, &stop).map_err(field)?;
        let class = scx_bodyq::classify_point(body, Point3::from(p), &mut budget, &stop)
            .map_err(|e| format!("{e:?}"))?;
        let scx_bodyq::PointClass::In(id) = class else {
            return Err(format!("Undecided at {p:?}"));
        };
        if (sample < 0.) != want || body.region(id).map(scx_brep::Region::is_solid) != Some(want) {
            return Err(format!("Wrong membership at {p:?}"));
        }
        match distance {
            Answer::Value(d) if (d < 0.) == want => distances += 1,
            Answer::Undecided { .. } => (),
            Answer::Value(d) => return Err(format!("Unexpected STEP distance at {p:?} {d}")),
        }
    }
    println!(
        "{} faces, {} edges, {} membership probes, {} resolved signed samples, {} bytes",
        body.faces().len(),
        body.edges().len(),
        points.len(),
        distances,
        text.len()
    );
    if let Some(path) = std::env::args_os().nth(1) {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    }
    Ok(())
}
