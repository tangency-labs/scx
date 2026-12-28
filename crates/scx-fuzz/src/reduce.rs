// Written for solidcorex. Apache-2.0.
//! Making a finding's input smaller while it stays the same finding.

use std::fs;
use std::io::{ErrorKind, Seek, Write};
use std::path::{Path, PathBuf};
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
    match out.status.code() {
        Some(0) => Ok(None),
        Some(1) => String::from_utf8_lossy(&out.stdout)
            .lines()
            .find_map(|line| line.strip_prefix("FOUND ")?.split_once(": "))
            .filter(|(name, _)| !name.is_empty())
            .map(|(name, _)| Some(name.to_owned()))
            .ok_or_else(|| "replay exited 1 without naming a finding".to_owned()),
        // A crash: a signal has no exit code, and where there are no signals (Windows) the code
        // is outside what a program gives itself.
        None => Ok(Some(out.status.to_string())),
        Some(code) if !(0..=255).contains(&code) => Ok(Some(out.status.to_string())),
        // In particular, 2 means replay itself failed.
        Some(code) => {
            let detail = String::from_utf8_lossy(&out.stderr);
            let mut error = format!("replay exited {code}");
            if !detail.trim().is_empty() {
                error.push_str(": ");
                error.push_str(detail.trim());
            }
            Err(error)
        }
    }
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

/// A new scratch file in the output's folder, thus on the same filesystem, for the final rename.
/// Its name is short and its own: the output's can be as long as a name can be. It is never the
/// output's, which need not exist yet. When `private`, only its owner can read it, from the
/// moment it is made (Unix): it gets every byte of the input.
fn scratch(out: &Path, private: bool) -> Result<(PathBuf, fs::File), String> {
    let mut options = fs::OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    if private {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    #[cfg(not(unix))]
    let _ = private;
    for n in 0..100 {
        let name = format!(".reduce-{}-{n}", std::process::id());
        // Some filesystems do not tell upper from lower case.
        if out
            .file_name()
            .is_some_and(|o| o.eq_ignore_ascii_case(&name))
        {
            continue;
        }
        let path = out.with_file_name(name);
        match options.open(&path) {
            Ok(file) => return Ok((path, file)),
            Err(e) if e.kind() == ErrorKind::AlreadyExists => {}
            Err(e) => return Err(format!("{}: {e}", path.display())),
        }
    }
    Err(format!("no free scratch file for {}", out.display()))
}

/// The mode for `file` to replace `out` with, when `out` is there. Of a link, the file it leads to
/// counts: what that keeps private stays so.
#[cfg(unix)]
fn instead(file: &fs::File, out: &Path) -> Result<Option<u32>, String> {
    use std::os::unix::fs::MetadataExt;
    let failed = |e: std::io::Error| format!("{}: {e}", out.display());
    let old = match fs::metadata(out) {
        Ok(old) if old.is_file() => old,
        Ok(_) => return Ok(None),
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(failed(e)),
    };
    let same_owner = old.uid() == file.metadata().map_err(failed)?.uid();
    kept(old.mode(), same_owner)
        .map(Some)
        .ok_or_else(|| format!("{}: belongs to another user", out.display()))
}

#[cfg(not(unix))]
fn instead(_file: &fs::File, _out: &Path) -> Result<Option<u32>, String> {
    Ok(None)
}

/// The mode of a file that replaces one with `mode`: its owner's rights to read and write, and
/// none for others. With an access list the group's part of a mode is the list's mask, so it does
/// not say what the group could do. No mode is as narrow when the owner is another.
#[cfg(unix)]
fn kept(mode: u32, same_owner: bool) -> Option<u32> {
    same_owner.then_some(mode & 0o600)
}

/// Gives `file`, which is about to become `out`, the rights [`instead`] says. A new output gets
/// the rights of any new file there, which an empty one shows.
#[cfg(unix)]
fn share(file: &fs::File, out: &Path) -> Result<(), String> {
    use std::os::unix::fs::{MetadataExt, PermissionsExt};
    let failed = |e: std::io::Error| format!("{}: {e}", out.display());
    let mode = if let Some(mode) = instead(file, out)? {
        mode
    } else {
        let (path, empty) = scratch(out, false)?;
        let mode = empty.metadata().map(|m| m.mode() & 0o777);
        fs::remove_file(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        mode.map_err(failed)?
    };
    file.set_permissions(fs::Permissions::from_mode(mode))
        .map_err(failed)
}

/// Elsewhere a file has the rights its folder gives it.
#[cfg(not(unix))]
fn share(_file: &fs::File, _out: &Path) -> Result<(), String> {
    Ok(())
}

/// Leave out records, then tokens. Only the scratch file sees the rejected candidates.
fn smaller(
    target: Target,
    mut text: String,
    path: &Path,
    mut file: &fs::File,
) -> Result<(String, usize), String> {
    let mut replay = |t: &str| {
        file.rewind()
            .and_then(|()| file.set_len(0))
            .and_then(|()| file.write_all(t.as_bytes()))
            .map_err(|e| format!("{}: {e}", path.display()))?;
        finding(target, path)
    };
    let want = replay(&text)?.ok_or("no finding in this file")?;
    println!("{want}: {} bytes", text.len());
    let mut same = |t: &str| Ok(replay(t)?.as_ref() == Some(&want));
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
    // The last attempt may have failed. Check the exact bytes about to be kept.
    if !same(&text)? {
        return Err(format!("the reduced input no longer reproduces {want}"));
    }
    Ok((want, text.len()))
}

/// Replace `out` only once the reduced input has reproduced the original finding.
pub fn reduce(target: Target, file: &Path, out: &Path) -> Result<ExitCode, String> {
    let bytes = fs::read(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    let (path, scratch) = scratch(out, true)?;
    // Asked first too: a refusal does not wait for the last replay.
    let done = instead(&scratch, out).and_then(|_| smaller(target, text, &path, &scratch));
    let result = done.and_then(|(want, len)| {
        share(&scratch, out)?;
        drop(scratch);
        fs::rename(&path, out).map_err(|e| format!("{}: {e}", out.display()))?;
        println!("{want}: {len} bytes in {}", out.display());
        Ok(ExitCode::SUCCESS)
    });
    if result.is_err() {
        let _ = fs::remove_file(&path);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An output that does not exist and has the name a scratch file would get is not created.
    #[test]
    fn the_scratch_file_is_never_the_output() {
        let dir = std::env::temp_dir().join(format!("scx-fuzz-scratch-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let first = format!(".reduce-{}-0", std::process::id());
        for name in [first.to_uppercase(), first] {
            let out = dir.join(name);
            let (path, _file) = scratch(&out, true).unwrap();
            assert_eq!(path.parent(), out.parent());
            assert!(!out.try_exists().unwrap());
            fs::remove_file(path).unwrap();
        }
        fs::remove_dir(dir).unwrap();
    }

    /// It holds the whole input, which can be private in a folder others can read.
    #[cfg(unix)]
    #[test]
    fn the_scratch_file_is_private_from_the_start() {
        use std::os::unix::fs::MetadataExt;
        let name = format!("scx-fuzz-private-{}", std::process::id());
        let (path, file) = scratch(&std::env::temp_dir().join(name), true).unwrap();
        let mode = file.metadata().unwrap().mode();
        fs::remove_file(path).unwrap();
        assert_eq!(mode & 0o077, 0, "{mode:o}");
    }

    #[cfg(unix)]
    #[test]
    fn no_one_gains_rights_to_an_output() {
        assert_eq!(kept(0o100_600, true), Some(0o600));
        assert_eq!(kept(0o100_664, true), Some(0o600));
        assert_eq!(kept(0o100_755, true), Some(0o600));
        assert_eq!(kept(0o100_440, true), Some(0o400));
        assert_eq!(kept(0o100_644, false), None);
    }
}
