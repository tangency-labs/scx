// Written for solidcorex. Apache-2.0.
//! Export the face boxes of one registered STEP body and replay unresolved
//! points on that same revision. See `step_filter/README.md` for the protocol.
#[path = "step_filter/enclosure.rs"]
mod enclosure;
#[path = "step_filter/mask_bench.rs"]
mod mask_bench;
#[path = "step_filter/planes.rs"]
mod planes;

use scx_brep::{Document, op::PlainCx};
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
        // If a charge fails, consume the rest of the request before
        // replying. This also works for a request larger than the pipe.
        let mut response = Vec::with_capacity(n as usize * 9);
        let mut exhausted = None;
        for row in 0..n {
            let mut point = [0.; 3];
            for axis in &mut point {
                input.read_exact(&mut word)?;
                *axis = f64::from_le_bytes(word);
            }
            if exhausted.is_some() {
                continue;
            }
            let (tag, d) = match field.sample_with(point, &mut budget, &stop) {
                Ok(d) if d.is_finite() => (0, d),
                Err(Error::Unknown) => (1, 0.),
                Err(Error::Unsupported) => (2, 0.),
                Err(Error::Limit) => {
                    exhausted = Some(row);
                    continue;
                }
                other => return Err(problem(other)),
            };
            response.push(tag);
            response.extend_from_slice(&d.to_le_bytes());
        }
        output.write_all(&[u8::from(exhausted.is_some())])?;
        output.write_all(&budget.used().to_le_bytes())?;
        if let Some(row) = exhausted {
            output.write_all(&row.to_le_bytes())?;
        } else {
            output.write_all(&response)?;
        }
        output.flush()?;
    }
    Ok(())
}

fn main() -> io::Result<()> {
    if std::env::args_os()
        .nth(1)
        .is_some_and(|arg| arg == "--bench-mask")
    {
        return mask_bench::run(io::stdin().lock(), io::BufWriter::new(io::stdout().lock()));
    }
    let mut registry = Registry::new();
    let raw = registry.insert_brep(1, 1, read_body()?).map_err(problem)?;
    let source = registry.brep(1, 1).map_err(problem)?;
    let field = raw.bind(&registry).map_err(problem)?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    let Some(boxes) = source
        .body()
        .faces()
        .map(enclosure::screening_box)
        .collect::<Option<Vec<_>>>()
    else {
        // Neither shader may use a tree that omits even one face.
        out.write_all(b"SBN2")?;
        out.write_all(&0_u32.to_le_bytes())?;
        out.flush()?;
        return replay(&field, io::stdin().lock(), out);
    };
    let planes = std::env::args_os()
        .nth(2)
        .is_some_and(|arg| arg == "--planes");
    out.write_all(if planes { b"SFP2" } else { b"SBF2" })?;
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

#[cfg(test)]
mod tests {
    use super::*;

    struct Meter;

    impl Field for Meter {
        fn sample(&self, p: [f64; 3]) -> Result<f64, Error> {
            Ok(p[0])
        }

        fn sample_with(&self, p: [f64; 3], budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 2)?;
            self.sample(p)
        }
    }

    #[test]
    fn exhausted_batch_has_no_prefix_and_preserves_the_next_request() -> io::Result<()> {
        let mut requests = Vec::new();
        for n in [3_u32, 1] {
            requests.extend(n.to_le_bytes());
            requests.extend(2_u64.to_le_bytes());
            for _ in 0..n {
                for v in [3_f64, 0., 0.] {
                    requests.extend(v.to_le_bytes());
                }
            }
        }
        let mut replies = Vec::new();
        replay(&Meter, &requests[..], &mut replies)?;
        let mut expected = vec![1];
        expected.extend(4_u64.to_le_bytes());
        expected.extend(1_u32.to_le_bytes());
        expected.push(0);
        expected.extend(2_u64.to_le_bytes());
        expected.push(0);
        expected.extend(3_f64.to_le_bytes());
        assert_eq!(replies, expected);
        Ok(())
    }
}
