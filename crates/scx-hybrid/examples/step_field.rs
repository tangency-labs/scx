// Written for solidcorex. Apache-2.0.
//! Query a single STEP solid as a field or subtract an implicit sphere.
//! Coordinates are millimetres. Output files must be new.
use scx_brep::{
    Document,
    op::{Cx, PlainCx},
};
use scx_field::{Field, Graph, Node};
use scx_hybrid::{Registry, Solid, native::BrepSolid};
use scx_num::{
    budget::{Budget, Stop},
    math::Affine,
};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::io::Write;

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

fn read(text: &str, cx: &mut Cx<'_>, work: &mut Budget) -> Result<BrepSolid, String> {
    let parsed = scx_p21::parse(text).map_err(explain)?;
    if !parsed.warnings.is_empty() {
        return Err("STEP parser warnings require inspection".into());
    }
    let mut options = scx_step::ReadOptions::default();
    options.closed_models = scx_step::ClosedModels::Surfaces;
    let imported = scx_step::import(&parsed.exchange, &options, cx).map_err(explain)?;
    // Even a clean body can have been scaled by a fallback unit or lost a placement.
    if let Some(warning) = imported.read.report.warnings.first() {
        return Err(format!(
            "STEP import warning requires inspection. {warning}"
        ));
    }
    let [part] = imported.built.as_slice() else {
        return Err("Expected one built STEP solid".into());
    };
    if !imported.read.skipped.is_empty()
        || !imported.unbuilt.is_empty()
        || !part.findings.is_clean()
        || part.kind != scx_step::SolidOrSheet::Solid
    {
        return Err("Expected a clean solid with no skipped or unbuilt bodies".into());
    }
    let [placement] = imported.read.products.placed.as_slice() else {
        return Err("Expected one placed body".into());
    };
    if placement.body != part.entity || placement.world.placed() != Some(&Affine::IDENTITY) {
        return Err("Resolve assembly placement before sampling".into());
    }
    let checked =
        scx_check::contract_with_budget(&part.body, cx, scx_check::Contacts::Manifold, work)
            .map_err(explain)?;
    BrepSolid::metered_only(checked.into_body()).map_err(explain)
}

fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [file, command, x, y, z, rest @ ..] = args.as_slice() else {
        return Err("Use INPUT.step probe X Y Z or INPUT.step cut X Y Z R NEW.step".into());
    };
    let number = |s: &str| {
        s.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| format!("Invalid coordinate or radius {s}"))
    };
    let center = [number(x)?, number(y)?, number(z)?];
    let cut = match (command.as_str(), rest) {
        ("probe", []) => None,
        ("cut", [r, path]) => Some((number(r)?, path)),
        _ => return Err("Expected probe X Y Z or cut X Y Z R NEW.step".into()),
    };
    let text = std::fs::read_to_string(file).map_err(explain)?;
    let out = evaluate(&text, center, cut.map(|(r, _)| r))?;
    if let (Some((_, path)), Some(output)) = (cut, out) {
        std::fs::File::create_new(path)
            .and_then(|mut f| f.write_all(output.as_bytes()))
            .map_err(explain)?;
    }
    Ok(())
}

fn evaluate(text: &str, center: [f64; 3], cut: Option<f64>) -> Result<Option<String>, String> {
    let doc = Document::default();
    let stop = Stop::new();
    let mut work = Budget::new(50_000_000);
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let mut registry = Registry::new();
    let solid = registry
        .insert_brep(1, 1, read(text, &mut cx, &mut work)?)
        .map_err(explain)?;
    let probe = |s: &Solid, work: &mut Budget| s.bind(&registry)?.sample_with(center, work, &stop);
    let before = match probe(&solid, &mut work) {
        Ok(value) => value,
        Err(scx_field::Error::Unknown) if cut.is_none() => {
            let snapshot = registry.brep(1, 1).map_err(explain)?;
            let class = snapshot
                .classify_at(center.into(), &mut work, &stop)
                .map_err(explain)?;
            let body = snapshot.body();
            let location = match class {
                scx_bodyq::PointClass::In(id) => {
                    if body.region(id).ok_or("Missing region")?.is_solid() {
                        "inside material"
                    } else {
                        "outside material"
                    }
                }
                scx_bodyq::PointClass::On(_) => "on the boundary within resolution",
                _ => return Err("Membership undecided".into()),
            };
            println!("Distance undecided at {center:?}, {location}");
            return Ok(None);
        }
        Err(e) => return Err(explain(e)),
    };
    println!("Signed distance at {center:?} = {before} mm");
    let Some(radius) = cut else {
        return Ok(None);
    };
    if radius <= 0. || before >= 0. {
        return Err("Expected a positive radius and a centre inside material".into());
    }
    let sphere = Solid::from_graph(Graph {
        nodes: vec![Node::Sphere { center, radius }],
        root: 0,
    })
    .map_err(explain)?;
    let shape = solid.difference(sphere).map_err(explain)?;
    let after = probe(&shape, &mut work).map_err(explain)?;
    if after <= 0. {
        return Err("Expected a positive field at the cut centre".into());
    }
    let native = shape
        .native_body(&registry, &doc, &mut work, &stop)
        .map_err(explain)?;
    let name = "Spherical cut";
    let out = write_bodies(
        name,
        &[Body::new(name, native.checked.body())],
        &WriteOptions::default(),
        &mut cx,
    )
    .map_err(explain)?
    .into_parts()
    .0
    .text;
    let reopened = read(&out, &mut cx, &mut work)?;
    let faces = reopened.body().faces().len();
    // Every point on an enclosed spherical wall ties at the centre.
    // Membership can still decide even when inversion is inconclusive.
    let body = reopened.body();
    let class = reopened
        .classify_at(center.into(), &mut work, &stop)
        .map_err(explain)?;
    if !matches!(class, scx_bodyq::PointClass::In(id)
        if body.region(id).is_some_and(|region| !region.is_solid()))
    {
        return Err("STEP readback did not confirm the cut centre is outside material".into());
    }
    println!("Cut field {after} mm, reopened centre in void, {faces} faces");
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{frame::Frame, units::Length};

    fn block_step(cx: &mut Cx<'_>) -> Result<String, String> {
        let block =
            scx_make::block(&Frame::WORLD, [Length::from_mm(8.); 3], cx).map_err(explain)?;
        Ok(write_bodies(
            "block",
            &[Body::new("block", &block.body)],
            &WriteOptions::default(),
            cx,
        )
        .map_err(explain)?
        .into_parts()
        .0
        .text)
    }

    #[test]
    fn refuse_an_unknown_length_prefix_before_sampling_or_cutting() -> Result<(), String> {
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(10_000_000);
        // The STEP reader warns and falls back to metres, making the block 1000 times larger.
        let step = block_step(&mut plain.cx(&doc))?.replace(".MILLI.", ".WIBBLE.");
        for cut in [None, Some(2.)] {
            let result = evaluate(&step, [4., 4., 7.], cut);
            assert!(matches!(result, Err(e) if e.contains("WIBBLE")));
        }
        Ok(())
    }

    #[test]
    fn a_probe_can_still_locate_a_point_in_the_boundary_band() -> Result<(), String> {
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(10_000_000);
        let mut cx = plain.cx(&doc);
        let step = block_step(&mut cx)?;
        let mut work = Budget::new(10_000_000);
        let snapshot = read(&step, &mut cx, &mut work)?;
        let p = [4., 4., 8. - snapshot.body().resolution().zone().mm() / 4.];
        let stop = Stop::new();
        assert_eq!(
            snapshot.query(p, &mut work, &stop),
            Err(scx_field::Error::Unknown)
        );
        assert!(matches!(
            snapshot.classify_at(p.into(), &mut work, &stop),
            Ok(scx_bodyq::PointClass::On(_))
        ));
        assert!(evaluate(&step, p, None)?.is_none());
        assert!(evaluate(&step, p, Some(1.)).is_err());
        Ok(())
    }

    #[test]
    fn cut_an_imported_block_and_reopen_the_pocket() -> Result<(), String> {
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(10_000_000);
        let mut cx = plain.cx(&doc);
        let step = block_step(&mut cx)?;
        let p = [4., 4., 7.];
        assert!(evaluate(&step, p, None)?.is_none());
        assert!(evaluate(&step, p, Some(-1.)).is_err());
        assert!(evaluate(&step, [10.; 3], Some(1.)).is_err());
        let edited = evaluate(&step, p, Some(2.))?.ok_or("Missing cut")?;
        let mut work = Budget::new(10_000_000);
        let checked = read(&edited, &mut cx, &mut work)?;
        assert_eq!(checked.body().faces().len(), 7);
        let mut registry = Registry::new();
        let solid = registry.insert_brep(1, 1, checked).map_err(explain)?;
        let field = solid.bind(&registry).map_err(explain)?;
        let stop = Stop::new();
        for (q, inside) in [([4.2, 4.3, 6.], false), ([4.2, 4.3, 4.], true)] {
            let value = field.sample_with(q, &mut work, &stop).map_err(explain)?;
            assert_eq!(value < 0., inside);
        }
        Ok(())
    }
}
