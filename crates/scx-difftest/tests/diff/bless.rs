// Written for solidcorex. Apache-2.0.
//! Writing a blessed file (a count file, a work baseline, a slow list) safely (PF2288).
//!
//! Two bless runs that wrote the same count files at once (two binaries started from one
//! worktree, then both killed) left files that mixed both runs' rows and read as
//! nondeterminism. So every bless goes through [`write`] or [`update`]:
//!
//! - **One process per file.** The first bless of a file takes an exclusive lock on a lock
//!   file beside it (`.<name>.bless-lock`, ignored by git) and keeps it until the process
//!   ends; the system drops it when the process dies, so a killed run leaves no stale lock.
//!   A second process that blesses the same file while the first lives fails at once,
//!   naming the file, instead of mixing rows into it.
//! - **One writer at a time in a process.** Several suites update one file (`slice_work.txt`
//!   holds `t_slice`'s, `t_slice7`'s and `t_local`'s rows); [`update`] reads, changes and
//!   writes it under one process-wide mutex, so no suite's rows are lost to another's.
//!   `t_slice7` still writes its rows directly: its whole text is the slice7 pin record's
//!   driver hash, so it moves to [`update`] with the next slice7 re-record. Until then, bless
//!   `SCX_BLESS_WORK` with `t_slice7` run alone.
//! - **Whole or not at all.** The new text goes to a temporary file in the same directory,
//!   which is then renamed over the old one: a run killed while writing leaves the old file
//!   or the new one, never part of either.

// A bless that cannot write fails the test run, naming the file: that is its job.
#![allow(clippy::panic)]

use std::fs::{File, OpenOptions, TryLockError};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// The lock files this process holds, by the file they guard; held until it ends.
static HELD: Mutex<Vec<(PathBuf, File)>> = Mutex::new(Vec::new());

/// Blesses `path` with `text`, replacing what it holds.
pub fn write(path: impl AsRef<Path>, text: impl AsRef<[u8]>) {
    update(path, |_| text.as_ref().to_vec());
}

/// Blesses `path` with what `change` makes of its current text (empty when it is missing).
pub fn update(path: impl AsRef<Path>, change: impl FnOnce(String) -> Vec<u8>) {
    let path = path.as_ref();
    let mut held = HELD
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if !held.iter().any(|(p, _)| p == path) {
        let lock = take(path);
        held.push((path.to_owned(), lock));
    }
    let old = std::fs::read_to_string(path).unwrap_or_default();
    let new = change(old);
    let tmp = beside(path, &format!(".bless-{}", std::process::id()));
    std::fs::write(&tmp, new).unwrap_or_else(|e| panic!("bless {}: {e}", tmp.display()));
    std::fs::rename(&tmp, path).unwrap_or_else(|e| panic!("bless {}: {e}", path.display()));
}

/// Whether a call's count line (the words after its key) now reads other than the blessed one
/// while its rank held (TG81). A count check that only fails where a rank drops never sees a
/// cause move inside a class (`unsupported nurbs` to `unsupported ssi_pair`), and the file goes
/// stale unseen; a move at the same rank fails until the file is blessed, so the new cause is
/// read once. A rank that rose is progress and is not asked for here.
pub fn moved_at_equal_rank(was: &str, now: &str, was_rank: u8, now_rank: u8) -> bool {
    was_rank == now_rank && was.trim_end() != now.trim_end()
}

/// `path`'s directory, with `.<file name><suffix>`.
fn beside(path: &Path, suffix: &str) -> PathBuf {
    let name = path
        .file_name()
        .map_or_else(Default::default, |n| n.to_string_lossy());
    path.with_file_name(format!(".{name}{suffix}"))
}

/// The exclusive lock on `path`'s lock file. Fails when another process holds it.
fn take(path: &Path) -> File {
    let at = beside(path, ".bless-lock");
    let file = OpenOptions::new()
        .create(true)
        .truncate(false)
        .write(true)
        .open(&at)
        .unwrap_or_else(|e| panic!("bless {}: the lock {}: {e}", path.display(), at.display()));
    match file.try_lock() {
        Ok(()) => file,
        Err(TryLockError::WouldBlock) => panic!(
            "bless {}: another process is blessing this file; run one bless at a time per \
             worktree (PF2288)",
            path.display()
        ),
        Err(TryLockError::Error(e)) => {
            panic!("bless {}: the lock {}: {e}", path.display(), at.display())
        }
    }
}

#[test]
fn a_bless_replaces_the_file_whole_and_updates_keep_every_writer_s_rows() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("bless_test");
    std::fs::create_dir_all(&dir).unwrap();
    let f = dir.join("count.txt");
    write(&f, "a 1\nb 2\n");
    assert_eq!(std::fs::read_to_string(&f).unwrap(), "a 1\nb 2\n");
    std::thread::scope(|s| {
        for k in 0..8 {
            let f = &f;
            s.spawn(move || {
                update(f, |old| format!("{old}w{k}\n").into_bytes());
            });
        }
    });
    let text = std::fs::read_to_string(&f).unwrap();
    for k in 0..8 {
        assert!(text.contains(&format!("w{k}\n")), "lost w{k}: {text}");
    }
    assert!(text.starts_with("a 1\nb 2\n"));
    assert!(!beside(&f, &format!(".bless-{}", std::process::id())).exists());
}

#[test]
fn a_second_process_cannot_take_a_held_bless_lock() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("bless_test_lock");
    std::fs::create_dir_all(&dir).unwrap();
    let f = dir.join("count.txt");
    write(&f, "x\n");
    // Another open file description stands for another process: flock locks belong to it.
    let other = OpenOptions::new()
        .write(true)
        .open(beside(&f, ".bless-lock"))
        .unwrap();
    assert!(matches!(other.try_lock(), Err(TryLockError::WouldBlock)));
}

#[test]
fn a_count_line_that_moves_at_its_rank_is_asked_to_be_blessed() {
    // the same line at the same rank: nothing to bless
    assert!(!moved_at_equal_rank(
        "unsupported nurbs pin=built",
        "unsupported nurbs pin=built",
        3,
        3
    ));
    // the cause moved inside one class (the 1140 #6 case): asked
    assert!(moved_at_equal_rank(
        "unsupported nurbs pin=built",
        "unsupported ssi_pair pin=built",
        3,
        3
    ));
    // the pin's own category moved at one rank: asked
    assert!(moved_at_equal_rank(
        "refused x pin=built",
        "refused x pin=refused",
        3,
        3
    ));
    // a rank that fell is the worse-than check's to report, one that rose is progress
    assert!(!moved_at_equal_rank(
        "built pin pin=built",
        "refused x pin=built",
        6,
        3
    ));
    assert!(!moved_at_equal_rank(
        "refused x pin=built",
        "built pin pin=built",
        3,
        6
    ));
    // a trailing newline or space is no move
    assert!(!moved_at_equal_rank(
        "built truth pin=built\n",
        "built truth pin=built",
        7,
        7
    ));
}
