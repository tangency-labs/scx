// Written for solidcorex. Apache-2.0.
//! Part of a path swept by itself: what its sweep names, read by the whole path's numbers.
//!
//! A sweep counts the pieces and corners of the path it is given, and tells a place on it by its
//! fraction of the length. A route that sweeps a stretch, a run or a half as a path of its own
//! hands on what that sweep refuses, or warns of, through a [`Within`], so the caller meets the
//! numbers of the path they gave. The part is made by [`part`], so that a joint that fails there,
//! before there is a path to sweep, is named the same way.

use scx_brep::op::{Warning, WarningKind};
use scx_num::units::Resolution;

use crate::error::{MakeError, renumber_frame};
use crate::frames::{FrameError, Path, Piece};

/// The path of `pieces`, a part of `whole` or the same restated, under its G1 rule
/// ([`Path::alike`]). `given`: by the index in `pieces`, the piece of `whole`.
///
/// # Errors
///
/// Those of [`Path::new`], the piece they name that of `whole`. A joint of `whole` can fail here
/// where `res` is finer than the resolution `whole` was made at, or where restating moves an end.
pub(super) fn part(
    whole: &Path,
    pieces: &[Piece],
    given: impl Fn(usize) -> usize,
    res: Resolution,
) -> Result<Path, FrameError> {
    whole.alike(pieces, res).map_err(|mut e| {
        // (making a path names no corner)
        renumber_frame(&mut e, given, |corner| corner);
        e
    })
}

/// By the piece of a part made of the pieces `pieces` with a lead before (the first of `leads`)
/// or after them, the whole path's piece: a lead goes by the piece next to it.
pub(super) fn led(mut pieces: Vec<usize>, leads: [bool; 2]) -> Vec<usize> {
    if let (true, Some(&first)) = (leads[0], pieces.first()) {
        pieces.insert(0, first);
    }
    if let (true, Some(&last)) = (leads[1], pieces.last()) {
        pieces.push(last);
    }
    pieces
}

/// A path that is part of another.
#[derive(Debug)]
pub(super) struct Within<'a> {
    whole: &'a Path,
    part: &'a Path,
    /// By the part's piece, the whole path's.
    pieces: Vec<usize>,
    /// Whether the first and the last piece of the part are leads: lines the whole path does not
    /// have, before the piece the part starts with and after the one it ends with.
    leads: [bool; 2],
}

impl<'a> Within<'a> {
    /// The pieces `pieces` of `whole`, in order, as the path `part`.
    pub(super) fn new(
        whole: &'a Path,
        part: &'a Path,
        pieces: impl IntoIterator<Item = usize>,
    ) -> Self {
        Self {
            whole,
            part,
            pieces: pieces.into_iter().collect(),
            leads: [false; 2],
        }
    }

    /// The same, `part` having a lead before (the first of `leads`) or after those pieces too
    /// ([`led`]).
    pub(super) fn with_leads(mut self, leads: [bool; 2]) -> Self {
        self.pieces = led(self.pieces, leads);
        self.leads = leads;
        self
    }

    /// The whole path's piece that the part's piece `q` is.
    pub(super) fn piece(&self, q: usize) -> usize {
        self.pieces.get(q).copied().unwrap_or(q)
    }

    /// The whole path's number of the part's corner `k`: that of the corner before the same
    /// piece, a closed path's closing corner the one after its last.
    pub(super) fn corner(&self, k: usize) -> usize {
        let mut starts = self.part.joints().enumerate();
        let Some((q, _)) = starts.by_ref().filter(|(_, j)| j.2.is_some()).nth(k) else {
            return k;
        };
        let piece = self.piece(q);
        if piece == 0 {
            return self.whole.corners().count();
        }
        let upto = self.whole.joints().take(piece + 1);
        upto.filter(|j| j.2.is_some()).count().saturating_sub(1)
    }

    /// The whole path's fraction at the part's fraction `f`: as far along the same piece. A place
    /// on a lead is where the lead meets the path.
    pub(super) fn fraction(&self, f: f64) -> f64 {
        let last = self.pieces.len().saturating_sub(1);
        let q = self.part.joints().filter(|j| j.1 <= f).count();
        let q = q.saturating_sub(1).min(last);
        let span = |path: &Path, i: usize| {
            let mut from = path.joints().skip(i).map(|j| j.1);
            let start = from.next().unwrap_or(1.0);
            (start, from.next().unwrap_or(1.0))
        };
        let (a, b) = span(self.part, q);
        let along = match self.leads {
            [true, _] if q == 0 => 0.0,
            [_, true] if q == last => 1.0,
            _ if b > a => ((f - a) / (b - a)).clamp(0.0, 1.0),
            _ => 0.0,
        };
        let (a, b) = span(self.whole, self.piece(q));
        // a piece's end is the next one's start, to the bit
        if along >= 1.0 { b } else { a + along * (b - a) }
    }

    /// `e`, met sweeping the part, as a sweep of the whole path names it.
    pub(super) fn error(&self, e: MakeError) -> MakeError {
        e.renumbered(|q| self.piece(q), |k| self.corner(k), |f| self.fraction(f))
    }

    /// `w`, met sweeping the part, likewise.
    pub(super) fn warning(&self, w: Warning) -> Warning {
        renumbered(w, |k| self.corner(k))
    }
}

/// `w` with the corner it names read as `corner` takes it.
pub(super) fn renumbered(w: Warning, corner: impl Fn(usize) -> usize) -> Warning {
    match w.kind {
        WarningKind::CornerNotMitred { corner: k } => Warning {
            kind: WarningKind::CornerNotMitred { corner: corner(k) },
            ..w
        },
        WarningKind::CornerCutFlat { corner: k } => Warning {
            kind: WarningKind::CornerCutFlat { corner: corner(k) },
            ..w
        },
        _ => w,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Entity;
    use scx_brep::RegionId;
    use scx_num::units::Resolution;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;
    use crate::error::{Defect, Refusal, Unsupported};
    use crate::frames::Stop;
    use crate::sweep::{LawFault, RailFault};

    /// The lines through `at`, in the plane `z = 0`.
    fn lines(at: &[[f64; 2]]) -> Vec<Piece> {
        let p = |q: [f64; 2]| Point3::new(q[0], q[1], 0.0);
        at.windows(2)
            .map(|w| Piece::Line {
                from: p(w[0]),
                to: p(w[1]),
            })
            .collect()
    }

    fn path(pieces: &[Piece]) -> Path {
        Path::new(pieces, Resolution::DEFAULT).unwrap()
    }

    /// Six pieces of length 10, 10, 20, 20, 10, 30 with a corner after the second, third and
    /// fifth: numbers 0, 1 and 2, before pieces 2, 3 and 5.
    fn open() -> Vec<Piece> {
        lines(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [40.0, 20.0],
            [50.0, 20.0],
            [50.0, 50.0],
        ])
    }

    /// Of every stretch of the path, each piece, corner and place is the path's own.
    #[test]
    fn every_stretch_of_a_path_names_the_paths_places() {
        let pieces = open();
        let whole = path(&pieces);
        // the length before each piece, and the corner number at its start
        let starts = [0.0, 10.0, 20.0, 40.0, 60.0, 70.0, 100.0];
        let corners = [None, None, Some(0), Some(1), None, Some(2)];
        for i in 0..6 {
            for j in i + 1..=6 {
                let part = path(&pieces[i..j]);
                let w = Within::new(&whole, &part, i..j);
                for q in 0..j - i {
                    assert_eq!(w.piece(q), i + q);
                }
                let inside: Vec<usize> = (i + 1..j).filter_map(|p| corners[p]).collect();
                for (k, &want) in inside.iter().enumerate() {
                    assert_eq!(w.corner(k), want, "{i}..{j}, corner {k}");
                }
                assert_eq!(part.corners().count(), inside.len());
                let long = starts[j] - starts[i];
                for f in [0.0, 0.1, 0.25, 0.5, 0.77, 1.0] {
                    let want = (starts[i] + f * long) / 100.0;
                    let got = w.fraction(f);
                    assert!((got - want).abs() < 1e-12, "{i}..{j} at {f}: {got} {want}");
                }
            }
        }
    }

    /// The end of a part is the fraction its next piece starts at, to the bit: `1/3 + (5/6 - 1/3)`
    /// is not `5/6`.
    #[test]
    fn a_part_ends_where_the_next_piece_starts() {
        let pieces = lines(&[[0.0, 0.0], [2.0, 0.0], [5.0, 0.0], [6.0, 0.0]]);
        let whole = path(&pieces);
        let part = path(&pieces[1..2]);
        let next = whole.joints().nth(2).unwrap().1;
        let w = Within::new(&whole, &part, 1..2);
        assert_eq!(w.fraction(1.0).to_bits(), next.to_bits());
        assert_eq!(w.fraction(0.0), whole.joints().nth(1).unwrap().1);
    }

    /// A run past a closed path's start: its corner there is the path's closing one, and a place
    /// after it is early on the path.
    #[test]
    fn a_run_through_the_start_of_a_closed_path_names_its_closing_corner() {
        let pieces = lines(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]);
        let whole = path(&pieces);
        assert_eq!(whole.corners().count(), 3);
        let part = path(&[pieces[2], pieces[3], pieces[0], pieces[1]]);
        let w = Within::new(&whole, &part, [2, 3, 0, 1]);
        assert_eq!([0, 1, 2].map(|k| w.corner(k)), [2, 3, 0]);
        for (f, want) in [(0.0, 0.5), (0.375, 0.875), (0.625, 0.125), (0.875, 0.375)] {
            assert!((w.fraction(f) - want).abs() < 1e-12, "{f}");
        }
    }

    /// A lead goes by the piece next to it, at the run's end there, and moves no other number.
    #[test]
    fn a_lead_is_named_by_the_piece_beside_it() {
        let pieces = open();
        let whole = path(&pieces);
        let before = lines(&[[15.0, 0.0], [20.0, 0.0]])[0];
        let from = Point3::new(50.0, 20.0, 0.0);
        let after = Piece::Line {
            from,
            to: from + Vec3::new(5.0, 0.0, 0.0),
        };
        // pieces 3 and 4, on one line; a lead before them, after them, and both
        let before = {
            let Piece::Line { from, to } = before else {
                panic!("a line")
            };
            let by = Vec3::new(0.0, 20.0, 0.0);
            Piece::Line {
                from: from + by,
                to: to + by,
            }
        };
        for (leads, given, want) in [
            (
                [true, false],
                vec![before, pieces[3], pieces[4]],
                vec![3, 3, 4],
            ),
            (
                [false, true],
                vec![pieces[3], pieces[4], after],
                vec![3, 4, 4],
            ),
            (
                [true, true],
                vec![before, pieces[3], pieces[4], after],
                vec![3, 3, 4, 4],
            ),
        ] {
            let part = path(&given);
            let w = Within::new(&whole, &part, 3..5).with_leads(leads);
            let got: Vec<usize> = (0..given.len()).map(|q| w.piece(q)).collect();
            assert_eq!(got, want);
            let at = part.joints().map(|j| j.1).collect::<Vec<_>>();
            if leads[0] {
                assert!((w.fraction(0.5 * at[1]) - 0.4).abs() < 1e-12);
                assert!((w.fraction(at[1]) - 0.4).abs() < 1e-12);
            }
            if leads[1] {
                let last = at[at.len() - 1];
                assert!((w.fraction(0.5 * (last + 1.0)) - 0.7).abs() < 1e-12);
                assert!((w.fraction(1.0) - 0.7).abs() < 1e-12);
            }
        }
    }

    /// Every error that names a place along a path, naming piece `p`, corner `k` and fraction
    /// `f`. Two pieces are `p` and `p + 1`, two fractions `f` and `f + 0.1`.
    fn placed(p: usize, k: usize, f: f64) -> Vec<MakeError> {
        let at = Point3::ORIGIN;
        let refused = [
            Refusal::TightArc {
                piece: p,
                radius: 1.0,
                reach: 2.0,
            },
            Refusal::HelixStations {
                piece: p,
                needed: 9,
            },
            Refusal::HelixPrecision { piece: p },
            Refusal::MitresMeet { piece: p },
            Refusal::ShortPiece {
                piece: p,
                length: 1.0,
            },
            Refusal::ArcTurn {
                piece: p,
                angle: 7.0,
            },
            Refusal::MeetsItself {
                first: f,
                second: f + 0.1,
            },
            Refusal::PiecesMeet {
                first: p,
                second: p + 1,
                at,
            },
            Refusal::PiecesUndecided {
                first: p,
                second: p + 1,
            },
        ];
        let unsupported = [
            Unsupported::WallsBesideAxis {
                piece: p,
                reach: 1.0,
                apart: 2.0,
            },
            Unsupported::HelixPiece { piece: p },
            Unsupported::CornerOnArc { corner: k },
            Unsupported::CornerCurved { corner: k },
            Unsupported::EndsWallLost { piece: p },
            Unsupported::CornerWallLost { piece: p },
        ];
        let frames = [
            FrameError::Gap { index: p, gap: 1.0 },
            FrameError::DoublesBack { index: p },
            FrameError::InPlane { index: p },
            FrameError::HelixCrossing { index: p },
            FrameError::NoCorner(k),
        ];
        let laws = [Stop::At(f), Stop::Corner(k)].into_iter().flat_map(|stop| {
            [
                LawFault::Crossing { stop },
                LawFault::SizedPast { stop },
                LawFault::Folds {
                    stop,
                    radius: 1.0,
                    reach: 2.0,
                    needs: 3.0,
                    crosses: true,
                },
                LawFault::AlongDirection { stop },
                LawFault::Rail {
                    rail: 1,
                    stop,
                    fault: RailFault::Short,
                },
                LawFault::RailsMeet { stop },
            ]
        });
        refused
            .into_iter()
            .chain(laws.map(Refusal::Law))
            .map(MakeError::Refused)
            .chain(unsupported.into_iter().map(MakeError::Unsupported))
            .chain(frames.map(|e| MakeError::Refused(Refusal::Path(e))))
            .chain(frames.map(|e| MakeError::Defect(Defect::Station(e))))
            .chain([MakeError::Defect(Defect::CornerUnrun { corner: k })])
            .collect()
    }

    #[test]
    fn every_error_with_a_place_along_the_path_is_renumbered() {
        for (e, want) in placed(1, 2, 0.25).into_iter().zip(placed(8, 9, 0.75)) {
            let got = e.renumbered(|q| q + 7, |k| k + 7, |f| f + 0.5);
            assert_eq!(got, want);
        }
    }

    /// A pair stays in order where the renumbering turns it round.
    #[test]
    fn a_pair_stays_in_order() {
        let round = |e: MakeError| e.renumbered(|q| 9 - q, |k| k, |f| 1.0 - f);
        let undecided =
            |first, second| MakeError::Refused(Refusal::PiecesUndecided { first, second });
        assert_eq!(round(undecided(2, 5)), undecided(4, 7));
        let itself = |first, second| MakeError::Refused(Refusal::MeetsItself { first, second });
        assert_eq!(round(itself(0.25, 0.5)), itself(0.5, 0.75));
    }

    /// Numbers that are no place along a path stay.
    #[test]
    fn other_errors_are_left_alone() {
        for e in [
            MakeError::Refused(Refusal::ClosedTurned { off: 1.0 }),
            MakeError::Unsupported(Unsupported::RegionsMeet {
                first: 1,
                second: 2,
            }),
            MakeError::Unsupported(Unsupported::RegionsTouch {
                first: 1,
                second: 2,
            }),
            MakeError::Refused(Refusal::Path(FrameError::Pieces(3))),
            MakeError::Refused(Refusal::Path(FrameError::Fraction(0.5))),
            MakeError::Refused(Refusal::Path(FrameError::Normal)),
            MakeError::Refused(Refusal::Law(LawFault::Twist(0.5))),
            MakeError::Refused(Refusal::Law(LawFault::EndScale(0.5))),
            MakeError::Refused(Refusal::Law(LawFault::LeastCrossing(0.5))),
            MakeError::Refused(Refusal::Law(LawFault::LeastSine(0.5))),
            MakeError::Refused(Refusal::Law(LawFault::InPathPlane)),
            MakeError::Defect(Defect::Interval),
        ] {
            assert_eq!(e.clone().renumbered(|q| q + 7, |k| k + 7, |f| f + 0.5), e);
        }
    }

    #[test]
    fn a_warning_names_the_paths_corner() {
        let pieces = open();
        let whole = path(&pieces);
        let part = path(&pieces[2..6]);
        let w = Within::new(&whole, &part, 2..6);
        let kinds: [fn(usize) -> WarningKind; 2] = [
            |corner| WarningKind::CornerNotMitred { corner },
            |corner| WarningKind::CornerCutFlat { corner },
        ];
        for kind in kinds {
            let warning = |corner| Warning {
                entity: Entity::Region(RegionId::OUTSIDE),
                kind: kind(corner),
            };
            assert_eq!(w.warning(warning(0)), warning(1));
            assert_eq!(w.warning(warning(1)), warning(2));
        }
    }
}
