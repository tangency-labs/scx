// Written for solidcorex. Apache-2.0.
//! Time signed distances on one STEP solid. See `step_corpus.md` for the batch driver.
use scx_brep::{Document, op::PlainCx};
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    math::Affine,
};

fn read(path: &std::ffi::OsStr) -> Result<BrepSolid, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("file {e}"))?;
    let parsed = scx_p21::parse(&text).map_err(|e| format!("parse {e:?}"))?;
    if !parsed.warnings.is_empty() {
        return Err(format!("parser_warnings {}", parsed.warnings.len()));
    }
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(1_000_000_000);
    let mut cx = plain.cx(&doc);
    let mut options = scx_step::ReadOptions::default();
    options.closed_models = scx_step::ClosedModels::Surfaces;
    let imported = scx_step::import(&parsed.exchange, &options, &mut cx)
        .map_err(|e| format!("import {e:?}"))?;
    // A clean solid can still have a fallback scale or a dropped placement.
    if let Some(warning) = imported.read.report.warnings.first() {
        return Err(format!("import_warning {warning}"));
    }
    if let Some(skipped) = imported.read.skipped.first() {
        return Err(format!("skipped {skipped:?}"));
    }
    if let Some(unbuilt) = imported.unbuilt.first() {
        return Err(format!(
            "unbuilt {} #{}",
            unbuilt.why.name(),
            unbuilt.entity
        ));
    }
    let [part] = imported.built.as_slice() else {
        return Err(format!("body_count {}", imported.built.len()));
    };
    if part.kind != scx_step::SolidOrSheet::Solid {
        return Err("sheet".into());
    }
    if !part.findings.is_clean() {
        return Err("findings".into());
    }
    let [placement] = imported.read.products.placed.as_slice() else {
        return Err(format!(
            "placement_count {}",
            imported.read.products.placed.len()
        ));
    };
    if placement.body != part.entity || placement.world.placed() != Some(&Affine::IDENTITY) {
        return Err("placement".into());
    }
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(1_000_000_000),
    )
    .map_err(|e| format!("contract {e:?}"))?;
    BrepSolid::metered_only(checked.into_body()).map_err(|e| format!("snapshot {e:?}"))
}

fn halton(mut i: u32, base: u32) -> f64 {
    let (mut x, mut place) = (0., 1.);
    while i > 0 {
        place /= f64::from(base);
        x += f64::from(i % base) * place;
        i /= base;
    }
    x
}

#[allow(
    clippy::disallowed_types,
    reason = "The benchmark clock measures work without steering the query."
)]
fn main() -> Result<(), String> {
    use std::time::Instant;

    let mut args = std::env::args_os().skip(1);
    let usage = "expected STEP path, points per group and work limit per point";
    let path = args.next().ok_or(usage)?;
    let count: u32 = args
        .next()
        .and_then(|v| v.to_str()?.parse().ok())
        .ok_or(usage)?;
    let limit: u64 = args
        .next()
        .and_then(|v| v.to_str()?.parse().ok())
        .ok_or(usage)?;
    if count == 0 || args.next().is_some() {
        return Err(usage.into());
    }

    let start = Instant::now();
    let model = match read(&path) {
        Ok(model) => model,
        Err(reason) => {
            let reason = reason.replace(['\r', '\n', '\t'], " ");
            println!("reject\t{}\t{reason}", start.elapsed().as_nanos());
            return Ok(());
        }
    };
    println!(
        "ready\t{}\t{}",
        start.elapsed().as_nanos(),
        model.body().faces().len()
    );

    let stop = Stop::new();
    let probe = |group: &str, [x, y, z]: [f64; 3]| {
        let mut budget = Budget::new(limit);
        let t = Instant::now();
        let result = model.query([x, y, z], &mut budget, &stop);
        let nanos = t.elapsed().as_nanos();
        let value = match result {
            Ok(d) if d.is_finite() => d.to_string(),
            Ok(_) => "NonFinite".into(),
            Err(e) => format!("{e:?}"),
        };
        println!(
            "{group}\t{x}\t{y}\t{z}\t{value}\t{}\t{nanos}",
            budget.used()
        );
    };

    let bounds = model.spatial_bounds();
    let [a, b, c] = bounds.min;
    let [d, e, f] = bounds.max;
    let span = (d - a).max(e - b).max(f - c);
    let anchors = model.body().span_points();
    for i in 1..=count {
        let [u, v, w] = [2, 3, 5].map(|base| halton(i, base) - 0.5);
        let scatter = [
            a + (0.5 + 1.2 * u) * (d - a),
            b + (0.5 + 1.2 * v) * (e - b),
            c + (0.5 + 1.2 * w) * (f - c),
        ];
        probe("box", scatter);
        let j = (halton(i, 7) * anchors.len() as f64) as usize;
        if let Some(p) = anchors.get(j) {
            let h = 0.002 * span;
            probe("rim", [p.x + h * u, p.y + h * v, p.z + h * w]);
        } else {
            // Solids without finite topological anchors still get a second sample.
            let point = [
                a + (0.5 - u) * (d - a),
                b + (0.5 - v) * (e - b),
                c + (0.5 - w) * (f - c),
            ];
            probe("box_fallback", point);
        }
    }
    Ok(())
}
