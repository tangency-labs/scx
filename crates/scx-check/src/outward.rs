// Written for solidcorex. Apache-2.0.
//! Whether each shell of a body faces the way its region says (`PF9299`):
//! [`Finding::InsideOut`] and [`Finding::ShellMisplaced`].
//!
//! `Draft::finish` asks the same of a shell's volume by quadrature, an estimate; a body whose
//! estimate is wrong, or that an edit built without the question, went through every test of
//! the check. Here only a certified answer is a finding:
//!
//! - **The side.** Which region a closed shell shows to infinity
//!   ([`beyond_shell`](scx_bodyq::beyond_shell)): a ray from outside its box, whose first hit
//!   is certified and clean, ends on that region's side. A shell of the outside must show the
//!   outside, and a bounded region (a solid or a void) must have a shell that shows another
//!   region, its skin: the rule of [`contract`](crate::contract)'s test 5, read without a
//!   volume, so the size of the shell and its distance from the origin do not enter. A cavity's
//!   lining shows its solid and is the skin of its void, so a void turned inwards, as it should
//!   be, is told from a lump turned inside out by the region it bounds.
//! - **The place.** A side is right wherever the shell lies. Of a region of two shells or
//!   more each must lie on the region's side of the others ([`shells_placed`]): a cavity
//!   recorded outside its solid's skin is that solid's lump turned inside out.
//!
//! A spent budget is [`Undecided::InsideOut`] or [`Undecided::ShellMisplaced`], never a
//! finding. A shell so thin that no ray settles it (each one within coincidence of an edge, or
//! leaving the shell within coincidence of entering it) is left unread, not found right: it
//! owes the proof ([`Owed::ShellFacing`](scx_num::cert::Owed::ShellFacing)), in every mode. A
//! shell whose edges do not balance has no inside and is not asked (a sheet).
//!
//! perf: the rays are work the check did not do before; they run last, on what the other
//! tests leave of the budget, so no other answer of the check changes.

use std::collections::BTreeMap;

use scx_bodyq::beyond_shell;
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId, RegionId, ShellId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::nest::{Placed, shells_placed};

/// What the test found, and what it could not decide.
#[derive(Default)]
pub(crate) struct Outward {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
    /// The shells no ray settles, owing [`Owed::ShellFacing`](scx_num::cert::Owed::ShellFacing).
    pub(crate) unchecked: Vec<ShellId>,
}

/// What one shell shows to infinity.
#[derive(Clone, Copy)]
enum Shown {
    Region(RegionId),
    /// Its edges do not balance: it has no inside.
    Open,
    /// The budget ran out.
    Short,
    /// No ray settles it.
    Unread,
}

/// How one shell stands to its region.
enum Way {
    /// It shows the region it should, or nothing is asked of it.
    Right,
    Wrong,
    /// The budget ran out.
    Short,
    /// No ray settles it.
    Unread,
}

impl Shown {
    /// `right` tells the regions the shell may show.
    fn way(self, right: impl Fn(RegionId) -> bool) -> Way {
        match self {
            Self::Region(r) if right(r) => Way::Right,
            Self::Region(_) => Way::Wrong,
            Self::Open => Way::Right,
            Self::Short => Way::Short,
            Self::Unread => Way::Unread,
        }
    }
}

pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Outward, CheckError> {
    let mut out = Outward::default();
    // By the shell's faces: the two shells of one closed surface show the same region.
    let mut kept: BTreeMap<Vec<FaceId>, Shown> = BTreeMap::new();
    for region in body.regions() {
        // Whether some shell is the region's skin, or may be; the first that is not; the first
        // that no ray decides.
        let (mut skin, mut inward, mut open, mut unread) = (false, None, None, None);
        for s in region.shells().filter(|s| s.faces().next().is_some()) {
            let shell = s.id();
            let mut key: Vec<FaceId> = s.faces().map(|(f, _)| f.id()).collect();
            key.sort_unstable();
            let read = match kept.get(&key) {
                Some(&read) => read,
                None => shown(body, shell, budget, cx)?,
            };
            kept.insert(key, read);
            if region.is_outside() {
                match read.way(|r| r == region.id()) {
                    Way::Right => {}
                    Way::Wrong => out.list.push(Finding::InsideOut { shell }),
                    Way::Short => out.undecided.push(short(shell)),
                    Way::Unread => out.unchecked.push(shell),
                }
            } else {
                match read.way(|r| r != region.id()) {
                    Way::Right => skin = true,
                    Way::Wrong => inward = inward.or(Some(shell)),
                    Way::Short => open = open.or(Some(shell)),
                    Way::Unread => unread = unread.or(Some(shell)),
                }
            }
        }
        if skin {
            continue;
        }
        match (unread, open, inward) {
            (Some(shell), ..) => out.unchecked.push(shell),
            (None, Some(shell), _) => out.undecided.push(short(shell)),
            (None, None, Some(shell)) => out.list.push(Finding::InsideOut { shell }),
            (None, None, None) => {}
        }
    }
    // A shell turned round has no side to place the others by.
    if out.list.is_empty() {
        match shells_placed(body, budget, cx) {
            Ok(Placed::Well) => {}
            Ok(Placed::Wrong(shell)) => out.list.push(Finding::ShellMisplaced { shell }),
            Ok(Placed::Open(shell)) => out.unchecked.push(shell),
            Err(e) if e.kind() == ErrorKind::Cancelled => return Err(CheckError::Cancelled),
            // Which shells were settled before the budget ran out is not told: each of a region
            // of several is open.
            Err(_) => {
                for region in body.regions() {
                    let shells: Vec<ShellId> = region
                        .shells()
                        .filter(|s| s.faces().next().is_some())
                        .map(scx_brep::Shell::id)
                        .collect();
                    if shells.len() > 1 {
                        out.undecided.extend(shells.iter().map(|&shell| {
                            Undecided::ShellMisplaced {
                                shell,
                                why: Why::Exhausted,
                            }
                        }));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The shell's side, the budget spent.
fn short(shell: ShellId) -> Undecided {
    Undecided::InsideOut {
        shell,
        why: Why::Exhausted,
    }
}

fn shown(
    body: &Brep,
    shell: ShellId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Shown, CheckError> {
    if scx_mass::shell_closed(body, shell).is_err() {
        return Ok(Shown::Open);
    }
    match beyond_shell(body, shell, budget, cx.stop) {
        Ok(Some(b)) => Ok(Shown::Region(b)),
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(CheckError::Cancelled),
        Err(e) if e.kind() == ErrorKind::Exhausted => Ok(Shown::Short),
        Ok(None) | Err(_) => Ok(Shown::Unread),
    }
}
