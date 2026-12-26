// Written for solidcorex. Apache-2.0.
//! The command line of the fuzz targets:
//!
//! ```text
//! scx-fuzz run [TARGET ...] [--seconds N] [--seed N] [--out DIR]   run targets side by side
//! scx-fuzz replay TARGET FILE                                      one input again
//! scx-fuzz reduce TARGET FILE OUT                                  a smaller input, same finding
//! ```
//!
//! `run` starts one process for each target, and starts it again when an input ended it. Each
//! writes an input to `DIR/TARGET/current.step` before it is run, so that none is lost. `run` and
//! `replay` exit 1 when they find something; what an earlier run left in `DIR` does not count.

mod reduce;
mod work;

use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::time::Duration;

use scx_fuzz::target::Target;

/// The most times one target is started again in a run.
const RESTARTS: u64 = 100;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let done = match args.as_slice() {
        ["run", rest @ ..] => run(rest),
        ["replay", target, file] => of(target).and_then(|t| work::replay(t, Path::new(file))),
        ["reduce", target, file, out] => {
            of(target).and_then(|t| reduce::reduce(t, Path::new(file), Path::new(out)))
        }
        // What `run` starts.
        ["work", target, seconds, seed, dir] => of(target).and_then(|t| {
            let seconds = Duration::from_secs(number(seconds)?);
            work::work(t, seconds, number(seed)?, Path::new(dir))
        }),
        _ => Err("usage: scx-fuzz run | replay | reduce (see the crate's README.md)".to_owned()),
    };
    done.unwrap_or_else(|e| {
        eprintln!("scx-fuzz: {e}");
        ExitCode::from(2)
    })
}

fn of(name: &str) -> Result<Target, String> {
    Target::of(name).ok_or_else(|| format!("no target `{name}`"))
}

fn number(s: &str) -> Result<u64, String> {
    s.parse().map_err(|e| format!("`{s}`: {e}"))
}

fn run(args: &[&str]) -> Result<ExitCode, String> {
    let (mut targets, mut seconds, mut seed) = (Vec::new(), 60, 1);
    let mut out = PathBuf::from("target/fuzz");
    let mut args = args.iter();
    while let Some(&a) = args.next() {
        let mut value = || args.next().ok_or_else(|| format!("{a} needs a value"));
        match a {
            "--seconds" => seconds = number(value()?)?,
            "--seed" => seed = number(value()?)?,
            "--out" => out = PathBuf::from(value()?),
            // Two of one target would write to the same directory.
            name => match of(name)? {
                t if targets.contains(&t) => return Err(format!("`{name}` is named twice")),
                t => targets.push(t),
            },
        }
    }
    if targets.is_empty() {
        targets.extend(Target::ALL);
    }
    println!(
        "seed {seed}, {seconds} s each, findings in {}",
        out.display()
    );
    let results: Vec<Result<usize, String>> = std::thread::scope(|s| {
        let running: Vec<_> = targets
            .iter()
            .map(|t| s.spawn(|| supervise(*t, seconds, seed, &out.join(t.name()))))
            .collect();
        running
            .into_iter()
            .map(|r| r.join().unwrap_or_else(|_| Err("panicked".to_owned())))
            .collect()
    });
    let mut found = 0;
    for (t, r) in targets.iter().zip(results) {
        let n = r.map_err(|e| format!("{}: {e}", t.name()))?;
        println!("{}: {n} findings", t.name());
        found += n;
    }
    Ok(ExitCode::from(u8::from(found > 0)))
}

/// Runs `target` for `seconds`, its process started again when an input ended it: the number of
/// findings of this run, all kept in `dir`.
fn supervise(target: Target, seconds: u64, seed: u64, dir: &Path) -> Result<usize, String> {
    let findings = work::Findings::of_new_run(dir)?;
    let me = std::env::current_exe().map_err(|e| e.to_string())?;
    let clock = work::Clock::start();
    for again in 0..RESTARTS {
        let left = seconds.saturating_sub(clock.passed().as_secs());
        if left == 0 {
            break;
        }
        let status = Command::new(&me)
            .args(["work", target.name(), &left.to_string()])
            .arg(seed.wrapping_add(again.wrapping_mul(1_000_003)).to_string())
            .arg(dir)
            .status()
            .map_err(|e| e.to_string())?;
        match status.code() {
            Some(0) => break,
            Some(work::ENDED) => {}
            Some(2) => return Err("the worker could not start".to_owned()),
            // A signal: a stack overflow or an allocation that failed ends the process.
            _ => findings.keep_abort(target, &status.to_string())?,
        }
    }
    Ok(findings.of_run()?.len())
}
