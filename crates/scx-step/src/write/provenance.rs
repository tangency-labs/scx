// Written for solidcorex. Apache-2.0.
//! What in a written body is not certified (research 105 §5.3, PF3480): counted per kind from
//! the written bodies' entities' records ([`Marks`]) and the surfaces' proof states
//! ([`NetProof`]), so no note can be forgotten. A sampled, deferred or decided body is written
//! as a certified one is (the owner 12-12: export indicates, never rejects), and says so twice:
//! in the [`Provenance`] the writer hands back beside the output, and in `not certified: ..`
//! lines the writer puts after every other line of the file's description
//! ([`Provenance::lines`]), which a reader gives back ([`Provenance::read`]). scx-cadir's and
//! scx-iges's writers count the same way.

use core::fmt;
use std::collections::BTreeMap;

use scx_brep::op::Marks;
use scx_num::cert::{Debts, Owed};
use scx_surface::NetProof;

/// What starts each of the writer's lines: a reader looks for it.
const PREFIX: &str = "not certified: ";

/// The longest description line a STEP header holds: ISO 10303-21's header schema has
/// `file_description.description : LIST [1:?] OF STRING (256)`.
pub const STEP_LINE: usize = 256;

/// What in a written body is not certified, counted per kind. Empty for a body every record and
/// net of which is certified.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Provenance {
    /// Debt (A) kinds: the written bodies' edges and vertices with a [`Basis::Sampled`] record,
    /// and the nets whose estimate is Sampled, per owed proof; and the parts and PMI records whose
    /// written figures rest on sampled gaps ([`Owed::FigureGaps`], row PF8739).
    pub sampled: BTreeMap<Owed, usize>,
    /// Bound (B) kinds: the written bodies' edges and vertices with a [`Basis::Deferred`]
    /// record, and the faces on a [`NetProof::Deferred`] net, per skipped proof.
    pub deferred: BTreeMap<Owed, usize>,
    /// Decision (C) kinds: the written bodies' edges and vertices with a [`Basis::Decided`]
    /// record, and the nets whose estimate is Decided, per site kind.
    pub decided: BTreeMap<Owed, usize>,
    /// Export-time approximations past the resolution: a STEP face written as its net where
    /// the net's gap over it is past the file's accuracy or not known ([`Owed::ExportNetGap`],
    /// PF3474).
    pub export: BTreeMap<Owed, usize>,
    /// Faces written on a net that states no finite bound at all.
    pub unbounded: usize,
}

/// A writer's `not certified` line this build cannot read: from a newer build (a proof or
/// group it does not know), or not the writer's at all. Never read as certified.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unreadable {
    /// The line, as it is in the file.
    pub line: String,
}

impl fmt::Display for Unreadable {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "a `not certified` line this build cannot read: {}",
            self.line
        )
    }
}

impl std::error::Error for Unreadable {}

impl Provenance {
    /// Nothing sampled, deferred, decided, unbounded or approximated past the resolution.
    #[must_use]
    pub fn is_certified(&self) -> bool {
        self.sampled.is_empty()
            && self.deferred.is_empty()
            && self.decided.is_empty()
            && self.export.is_empty()
            && self.unbounded == 0
    }

    /// Counts a written body's edge or vertex's marks.
    pub fn mark(&mut self, m: Marks) {
        self.debts(m.0);
    }

    /// Counts each of `debts` in its group.
    fn debts(&mut self, debts: Debts) {
        for o in debts.sampled() {
            *self.sampled.entry(o).or_default() += 1;
        }
        for o in debts.deferred() {
            *self.deferred.entry(o).or_default() += 1;
        }
        for o in debts.decided() {
            *self.decided.entry(o).or_default() += 1;
        }
    }

    /// Counts the marks of every edge and vertex of `body`, written or not: a collapsed (pole)
    /// edge has no form in the file, but its record and its uses' bounds are the body's, so the
    /// counts are [`scx_brep::op::sampled_warnings`]', [`scx_brep::op::deferred`]'s and
    /// [`scx_brep::op::decided`]'s exactly.
    pub fn mark_body(&mut self, body: &scx_brep::Brep) {
        for e in body.edges() {
            self.mark(Marks::of_edge(e));
        }
        for v in body.vertices() {
            self.mark(Marks::of_vertex(v));
        }
    }

    /// Counts a face written on (or by the definition of) a procedural surface whose net is
    /// `proof`: a Deferred net by its basis, and one with no finite bound as unbounded. A
    /// certified or unproven net with a finite bound states it, which the writer records.
    pub fn net(&mut self, proof: NetProof) {
        let bound = match proof {
            NetProof::Certified { bound } | NetProof::Unproven { bound, .. } => bound,
            NetProof::Deferred { estimate, basis } => {
                self.debts(basis.debts());
                estimate
            }
        };
        if !bound.is_finite() {
            self.unbounded += 1;
        }
    }

    /// Counts one export-time approximation owing `owed`.
    pub fn export(&mut self, owed: Owed) {
        *self.export.entry(owed).or_default() += 1;
    }

    /// Counts one part, ply, PMI record or item stated by itself (a body, face or edge) whose written figures rest on gaps that are only sampled.
    pub(crate) fn figures(&mut self) {
        *self.sampled.entry(Owed::FigureGaps).or_default() += 1;
    }

    /// The file's lines, none when certified, each at most [`STEP_LINE`] characters: see
    /// [`Self::lines_within`].
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        self.lines_within(STEP_LINE)
    }

    /// The file's lines, none when certified: one per group (sampled, deferred, decided,
    /// export, unbounded, in that order), each `not certified: `, the group and its proofs'
    /// record words ([`Owed::record_word`]) with their counts, e.g. `not certified: sampled
    /// blend_net 3, march_cert 1`, then `not certified: unbounded 1`. A group longer than
    /// `width` characters goes on as many lines of the same group as it needs, split between
    /// proofs. The writer puts them after every other line (a reader takes them from the end),
    /// so a certified body's file is unchanged.
    #[must_use]
    pub fn lines_within(&self, width: usize) -> Vec<String> {
        let mut out = Vec::new();
        for (group, map) in [
            ("sampled", &self.sampled),
            ("deferred", &self.deferred),
            ("decided", &self.decided),
            ("export", &self.export),
        ] {
            let mut line = String::new();
            for (o, n) in map {
                let item = format!("{} {n}", o.record_word());
                if !line.is_empty() && line.len() + 2 + item.len() > width {
                    out.push(core::mem::take(&mut line));
                }
                if line.is_empty() {
                    line = format!("{PREFIX}{group} {item}");
                } else {
                    line.push_str(", ");
                    line.push_str(&item);
                }
            }
            if !line.is_empty() {
                out.push(line);
            }
        }
        if self.unbounded > 0 {
            out.push(format!("{PREFIX}unbounded {}", self.unbounded));
        }
        out
    }

    /// The provenance a file's description lines state (a STEP file's `FILE_DESCRIPTION`, a
    /// model's description, an IGES start section): read from the trailing run of lines that
    /// start `not certified: `, which the writer always puts last ([`Self::lines_within`]),
    /// merged. `Ok(None)` where the last line is not such a line (a certified body's file).
    /// Going back from the end, a line that names no group ends the writer's lines (a caller's
    /// own line such as `not certified: see the review notes`) once one of the writer's lines
    /// is read.
    ///
    /// # Errors
    ///
    /// [`Unreadable`] for a writer's line this build cannot read (a proof or group it does not
    /// know, a count that is not a number, a proof named twice), so that a file from a newer
    /// build never reads as certified. A caller's own prefixed line as the file's last line
    /// reads as unreadable too (it overstates, which is harmless).
    pub fn read<S: AsRef<str>>(lines: &[S]) -> Result<Option<Self>, Unreadable> {
        let mut p = Self::default();
        let mut any = false;
        for l in lines.iter().rev() {
            let l = l.as_ref();
            let Some(rest) = l.strip_prefix(PREFIX) else {
                break;
            };
            let bad = || Unreadable { line: l.to_owned() };
            let (group, items) = rest.split_once(' ').unwrap_or((rest, ""));
            let map = match group {
                "sampled" => &mut p.sampled,
                "deferred" => &mut p.deferred,
                "decided" => &mut p.decided,
                "export" => &mut p.export,
                "unbounded" => {
                    if p.unbounded > 0 {
                        return Err(bad());
                    }
                    p.unbounded = items.parse().ok().filter(|&n| n > 0).ok_or_else(bad)?;
                    any = true;
                    continue;
                }
                _ if any => break,
                _ => return Err(bad()),
            };
            for item in items.split(", ") {
                let (word, n) = item.split_once(' ').ok_or_else(bad)?;
                let o = Owed::from_record_word(word).ok_or_else(bad)?;
                let n: usize = n.parse().map_err(|_| bad())?;
                if map.insert(o, n).is_some() {
                    return Err(bad());
                }
            }
            any = true;
        }
        Ok(any.then_some(p))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::cert::Basis;

    /// The lines name each kind with its proofs' record words and counts, and read back to
    /// the same provenance; a net with no finite estimate counts as deferred and unbounded.
    #[test]
    fn the_lines_read_back() {
        let mut p = Provenance::default();
        assert!(p.lines().is_empty());
        let rib = Basis::Sampled {
            owed: Owed::RibTrace,
        };
        let gap = Basis::Deferred {
            owed: Owed::PcurveEdgeGap,
        };
        p.mark(Marks(rib.join(gap).debts()));
        p.net(NetProof::Deferred {
            estimate: f64::INFINITY,
            basis: Basis::Deferred {
                owed: Owed::BlendNet,
            },
        });
        p.net(NetProof::Certified { bound: 1e-9 });
        p.export(Owed::ExportNetGap);
        assert_eq!(p.unbounded, 1);
        assert_eq!(p.deferred.len(), 2);
        let lines = p.lines();
        assert_eq!(lines.len(), 4, "{lines:?}");
        assert_eq!(lines[0], "not certified: sampled rib_trace 1");
        assert!(
            lines[1].starts_with("not certified: deferred "),
            "{lines:?}"
        );
        assert_eq!(lines[2], "not certified: export export_net_gap 1");
        assert_eq!(lines[3], "not certified: unbounded 1");
        let mut file = vec!["other".to_owned()];
        file.extend(lines);
        assert_eq!(Provenance::read(&file), Ok(Some(p)));
        assert_eq!(Provenance::read::<&str>(&[]), Ok(None));
        assert_eq!(Provenance::read(&["other"]), Ok(None));
    }

    /// A caller's own `not certified: ..` line before the writer's does not hide them
    /// (export-review-1 FIX 2), and one after a writer's line cannot occur (the writer's are
    /// last); as the last line of a certified file it reads unreadable, never certified.
    #[test]
    fn a_callers_prefixed_line_does_not_hide_the_writers() {
        let caller = "not certified: see the review notes";
        let lines = [caller, "not certified: sampled rib_trace 1"];
        let mut want = Provenance::default();
        want.sampled.insert(Owed::RibTrace, 1);
        assert_eq!(Provenance::read(&lines), Ok(Some(want)));
        assert_eq!(
            Provenance::read(&[caller]),
            Err(Unreadable {
                line: caller.to_owned()
            })
        );
    }

    /// A line from a newer build, naming a proof or a group this build does not know, is
    /// unreadable, never certified (export-review-1 FIX 2); so is a bad count or a repeat.
    #[test]
    fn a_line_from_a_newer_build_is_unreadable() {
        for line in [
            "not certified: sampled no_such_kind 1",
            "not certified: no_such_group thing 1",
            "not certified: sampled rib_trace x",
            "not certified: sampled rib_trace 1, rib_trace 2",
            "not certified: unbounded",
            "not certified: unbounded 0",
        ] {
            assert_eq!(
                Provenance::read(&["mine", line]),
                Err(Unreadable {
                    line: line.to_owned()
                }),
                "{line}"
            );
        }
    }

    /// Every proof sampled: the group goes on over several lines, each at most the STEP
    /// header's 256 characters (export-review-1 FIX 3), and reads back merged.
    #[test]
    fn a_long_group_is_split_at_256_characters() {
        let mut p = Provenance::default();
        for (k, o) in Owed::ALL.into_iter().enumerate() {
            p.sampled.insert(o, k + 1);
            p.deferred.insert(o, 1);
        }
        let lines = p.lines();
        assert!(lines.len() > 2, "{lines:?}");
        for l in &lines {
            assert!(l.len() <= STEP_LINE, "{} characters: {l}", l.len());
            assert!(l.starts_with(PREFIX));
        }
        assert!(lines.iter().filter(|l| l.contains(" sampled ")).count() > 1);
        assert_eq!(Provenance::read(&lines), Ok(Some(p.clone())));
        // the IGES start section's 72 columns
        let narrow = p.lines_within(72);
        assert!(narrow.iter().all(|l| l.len() <= 72), "{narrow:?}");
        assert_eq!(Provenance::read(&narrow), Ok(Some(p)));
    }
}
