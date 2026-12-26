// Written for solidcorex. Apache-2.0.
//! Making a finding's input smaller while it stays the same finding.

use std::fs;
use std::path::Path;
use std::process::{Command, ExitCode};

use scx_fuzz::mutate::{records, tokens};
use scx_fuzz::target::Target;

/// The finding `file` gives in a process of its own: its name, or the signal it ended by.
fn finding(target: Target, file: &Path) -> Result<Option<String>, String> {
    let me = std::env::current_exe().map_err(|e| e.to_string())?;
    let out = Command::new(me)
        .args(["replay", target.name()])
        .arg(file)
        .output()
        .map_err(|e| e.to_string())?;
    let said = String::from_utf8_lossy(&out.stdout);
    Ok(match out.status.code() {
        Some(0) => None,
        Some(1) => said
            .lines()
            .find_map(|l| l.strip_prefix("FOUND ")?.split(':').next())
            .map(str::to_owned),
        _ => Some(out.status.to_string()),
    })
}

/// Leaves out runs of `pieces`, shorter and shorter, while `same` holds of the rest.
fn without(
    mut pieces: Vec<String>,
    same: &mut impl FnMut(&str) -> Result<bool, String>,
) -> Result<Vec<String>, String> {
    let mut run = pieces.len().div_ceil(2);
    while run > 0 {
        let mut i = 0;
        while i < pieces.len() {
            let mut rest = pieces.clone();
            rest.drain(i..(i + run).min(pieces.len()));
            if same(&rest.concat())? {
                pieces = rest;
            } else {
                i += run;
            }
        }
        run /= 2;
    }
    Ok(pieces)
}

/// Writes to `out` a smaller input than `file` with the same finding: records left out, then
/// tokens.
pub fn reduce(target: Target, file: &Path, out: &Path) -> Result<ExitCode, String> {
    let bytes = fs::read(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let mut text = String::from_utf8_lossy(&bytes).into_owned();
    let write = |t: &str| fs::write(out, t).map_err(|e| format!("{}: {e}", out.display()));
    write(&text)?;
    let want = finding(target, out)?.ok_or("no finding in this file")?;
    println!("{want}: {} bytes", text.len());
    let mut same = |t: &str| {
        write(t)?;
        Ok(finding(target, out)?.as_ref() == Some(&want))
    };
    let cut = |t: &str, ends: Vec<usize>| {
        let mut from = 0;
        let mut v = Vec::new();
        // Not inside a character: a token is bytes.
        for end in ends.into_iter().chain([t.len()]) {
            if !t.is_char_boundary(end) {
                continue;
            }
            v.push(t.get(from..end).unwrap_or("").to_owned());
            from = end;
        }
        v
    };
    let ends = records(text.as_bytes()).iter().map(|r| r.end).collect();
    text = without(cut(&text, ends), &mut same)?.concat();
    let ends = tokens(text.as_bytes()).iter().map(|(_, r)| r.end).collect();
    text = without(cut(&text, ends), &mut same)?.concat();
    write(&text)?;
    println!("{want}: {} bytes in {}", text.len(), out.display());
    Ok(ExitCode::SUCCESS)
}
