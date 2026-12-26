// Written for solidcorex. Apache-2.0.
//! Export the face boxes of one registered STEP body and replay unresolved
//! points on that same revision. See `step_filter/README.md` for the protocol.
#[path = "step_filter/planes.rs"]
mod planes;

use scx_brep::{Document, Face, op::PlainCx};
use scx_field::{Error, Field};
use scx_hybrid::{Registry, native::BrepSolid};
use scx_num::budget::{Budget, Stop};
use std::io::{self, BufRead, Write};

fn problem(e: impl std::fmt::Debug) -> io::Error {
    io::Error::other(format!("{e:?}"))
}

fn read_body() -> io::Result<BrepSolid> {
    let path = std::env::args_os()
        .nth(1)
        .ok_or_else(|| io::Error::other("usage: step_filter PART.step [--planes]"))?;
    let file = std::fs::read_to_string(path)?;
    let exchange = scx_p21::parse(&file).map_err(problem)?.exchange;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(2_000_000_000);
    let imported = scx_step::import(
        &exchange,
        &scx_step::ReadOptions::default(),
        &mut plain.cx(&doc),
    )
    .map_err(problem)?;
    if !imported.unbuilt.is_empty() || imported.built.len() != 1 {
        return Err(io::Error::other("expected exactly one STEP body"));
    }
    let part = imported
        .built
        .into_iter()
        .next()
        .ok_or_else(|| io::Error::other("missing body"))?;
    if !part.findings.is_clean() {
        return Err(problem(part.findings));
    }
    let solid = BrepSolid::metered_only(part.body).map_err(problem)?;
    scx_check::contract(
        solid.body(),
        &mut plain.cx(&doc),
        scx_check::Contacts::Manifold,
    )
    .map_err(problem)?;
    Ok(solid)
}

fn replay(field: &impl Field, mut input: impl BufRead, mut output: impl Write) -> io::Result<()> {
    let stop = Stop::new();
    while !input.fill_buf()?.is_empty() {
        let mut count = [0u8; 4];
        input.read_exact(&mut count)?;
        let n = u32::from_le_bytes(count);
        if n > 65_536 {
            return Err(io::Error::other("batch too large"));
        }
        let mut word = [0u8; 8];
        input.read_exact(&mut word)?;
        let mut budget = Budget::new(u64::from_le_bytes(word));
        // Buffer the response until every point succeeds. An error (including
        // exhaustion) terminates the session without returning a partial batch.
        let mut response = Vec::with_capacity(n as usize * 9);
        for _ in 0..n {
            let mut point = [0.; 3];
            for axis in &mut point {
                input.read_exact(&mut word)?;
                *axis = f64::from_le_bytes(word);
            }
            let (tag, d) = match field.sample_with(point, &mut budget, &stop) {
                Ok(d) if d.is_finite() => (0, d),
                Err(Error::Unknown) => (1, 0.),
                Err(Error::Unsupported) => (2, 0.),
                other => return Err(problem(other)),
            };
            response.push(tag);
            response.extend_from_slice(&d.to_le_bytes());
        }
        output.write_all(&budget.used().to_le_bytes())?;
        output.write_all(&response)?;
        output.flush()?;
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let mut registry = Registry::new();
    let raw = registry.insert_brep(1, 1, read_body()?).map_err(problem)?;
    let source = registry.brep(1, 1).map_err(problem)?;
    let field = raw.bind(&registry).map_err(problem)?;
    let boxes = source
        .body()
        .faces()
        .map(Face::bounding_box)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| io::Error::other("missing face bounds"))?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    let planes = std::env::args_os()
        .nth(2)
        .is_some_and(|arg| arg == "--planes");
    out.write_all(if planes { b"SFP1" } else { b"SBF1" })?;
    out.write_all(&u32::try_from(boxes.len()).map_err(problem)?.to_le_bytes())?;
    for b in boxes {
        for p in [b.min(), b.max()] {
            for x in p.to_array() {
                out.write_all(&x.to_le_bytes())?;
            }
        }
    }
    if planes {
        planes::write(source.body(), &mut out)?;
    }
    out.flush()?;
    replay(&field, io::stdin().lock(), out)
}
