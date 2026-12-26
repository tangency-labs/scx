// Written for solidcorex. Apache-2.0.
//! Time signed distances on one STEP solid. See `step_corpus.md` for the batch driver.
use scx_bodyq::{PointClass, classify_point};
use scx_brep::{Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    math::Affine,
    vector3d::Point3,
};

fn read(
    path: &std::ffi::OsStr,
    changes: &mut Vec<String>,
) -> Result<(BrepSolid, &'static str), String> {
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
    // Retain each body's changes even if a later check rejects the file.
    for part in &imported.built {
        let id = part.entity;
        for note in &part.notes {
            changes.push(format!("note\t{id}\t{note:?}"));
        }
        for r in &part.raised {
            changes.push(format!(
                "raised\t{id}\t{}\t{}\t{}\t{}",
                r.entity,
                r.gap.name(),
                r.before,
                r.after
            ));
        }
    }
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
    let placement = match imported.read.products.placed.as_slice() {
        [] => "body_local",
        [p] if p.body == part.entity && p.world.placed() == Some(&Affine::IDENTITY) => "identity",
        [_] => return Err("placement".into()),
        many => return Err(format!("placement_count {}", many.len())),
    };
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(1_000_000_000),
    )
    .map_err(|e| format!("contract {e:?}"))?;
    let model =
        BrepSolid::metered_only(checked.into_body()).map_err(|e| format!("snapshot {e:?}"))?;
    Ok((model, placement))
}

// Replay only after all timed calls. A diagnosis neither changes the
// original result nor contributes to the measured query work.
fn diagnose(model: &BrepSolid, p: Point3, budget: &mut Budget, stop: &Stop) -> &'static str {
    match model.closest_with(p, budget, stop) {
        Ok(hit) if !hit.exact => "nearest",
        Ok(hit) if hit.distance.mm() > 0. => match classify_point(model.body(), p, budget, stop) {
            Ok(PointClass::On(_)) => "coincident",
            Ok(_) => "other",
            Err(_) => "classification_failed",
        },
        Ok(_) => "other",
        Err(_) => "closest_failed",
    }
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
    let mut changes = Vec::new();
    let result = read(&path, &mut changes);
    let prepare = start.elapsed().as_nanos();
    for change in changes {
        println!("{change}");
    }
    let (model, placement) = match result {
        Ok(ready) => ready,
        Err(reason) => {
            let reason = reason.replace(['\r', '\n', '\t'], " ");
            println!("reject\t{prepare}\t{reason}");
            return Ok(());
        }
    };
    println!(
        "ready\t{prepare}\t{}\t{placement}",
        model.body().faces().len()
    );

    let stop = Stop::new();
    let mut unresolved = Vec::new();
    let mut probe = |group: &str, [x, y, z]: [f64; 3]| {
        let mut budget = Budget::new(limit);
        let t = Instant::now();
        let result = model.query([x, y, z], &mut budget, &stop);
        let nanos = t.elapsed().as_nanos();
        let value = match result {
            Ok(d) if d.is_finite() => d.to_string(),
            Ok(_) => "NonFinite".into(),
            Err(Error::Unknown) => {
                unresolved.push(Point3::new(x, y, z));
                "Unknown".into()
            }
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
    for p in unresolved {
        let mut work = Budget::new(limit);
        let why = diagnose(&model, p, &mut work, &stop);
        println!("diagnosis\t{why}\t{}", work.used());
    }
    Ok(())
}
