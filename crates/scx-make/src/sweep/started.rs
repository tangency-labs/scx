// Written for solidcorex. Apache-2.0.
//! A closed path started inside one of its pieces (PF4039). Where a closed path is given
//! starting part way along a line or an arc, its last and first pieces are the two halves of
//! that one piece. A cornered sweep (module `cornered`) plans its runs, leads and cuts from
//! the pieces as given, so such a path was planned as a different path from the same path
//! started at a corner: round the sector past 295 degrees, started in the middle of its arc,
//! it came out 33 to 45 short with no warning, and started at a third of it, refused
//! `CornerWallLost`, where every start at a corner builds the swept set.
//!
//! The swept set does not depend on where a closed path starts. So before the cornered route
//! plans anything, such a path is restated from its first corner, the two halves joined into
//! the piece they are ([`restarted`]), the profile carried to that corner by the path's own
//! frame, and the faces of that sweep named back by the pieces and corners as given
//! ([`Restart::named`]): both halves name the joined piece's wall, as the lines of a straight
//! run name its one wall.

use core::cmp::Ordering;

use scx_brep::op::{Warning, WarningKind};
use scx_num::frame::Frame;
use scx_num::units::Resolution;

use super::walls::SweepFaces;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{FrameError, G1_TANGENTS, Path, Piece, Stop, frames};

/// A closed path restated from its first corner ([`restarted`]).
pub(super) struct Restart {
    /// The path from its first corner, the two halves of the piece it was started in joined.
    pub path: Path,
    /// The profile's plane carried to that corner.
    pub plane: Frame,
    /// The given path's piece count.
    given: usize,
    /// The given index of the piece the restated path starts with.
    first: usize,
    /// The given path's corner count.
    corners: usize,
    /// The fraction of the given path at which the restated path starts.
    start: f64,
}

/// The most a point stated in `f64` lies off the line through two others it was made on, as
/// a multiple of the largest coordinate's magnitude among the three: each point carries its
/// coordinates' rounding (a half ulp per rounded add or turn, a few for a point turned and
/// moved), and the offset measured from them the rounding of one cross product. The slack
/// the volume map gives a turned line's points (`16 eps (1 + |a|)`).
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// Whether pieces `a` and `b`, `b` going on from `a`, are the two halves of one piece: two
/// lines whose joint lies on the line through their outer ends to the coordinates' rounding
/// ([`ROUNDING`]), both going its way (PF4125), or two arcs of one circle turning the same
/// way; for either, `b`'s start tangent `a`'s end tangent within the frames' G1 rule does too.
/// The joined piece; `None` otherwise.
///
/// Two lines are one line split, not by their tangents alone: a half as short as the zone has
/// a tangent known only to the coordinates' rounding over its length, so far from the origin
/// (4000 mm out, rounding about 1e-12 mm over a 1e-5 mm half) the G1 rule read the two halves
/// of one line as a corner of about 1e-7, which the walls then built short. Where the joint
/// lies off the line by more than the rounding, the two lines are a real corner, however
/// small, and are swept as the path states them, mitred: joining them sweeps a different
/// path. Joining wherever the joint is within the zone (the first PF4125 tip) built a
/// 1.35e-5 chamfer at 42 degrees as a sharp corner (156.0 for 154.4619) and a kink 9e-6 off
/// a 10 mm side straight (1.6e-5 off its volume); a turn invisible at the profile's reach
/// (`reach |t1 - t0| <= zone`, [`smooth_within`](crate::smooth_within)) still moves
/// the volume by the section's area times its centroid's offset times the turn, 1.3e-5 for a
/// kink 7e-6 off a 10 mm side under a 3 by 1 bar.
fn joined(a: &Piece, b: &Piece, zone: f64) -> Option<Piece> {
    let (_, ta) = a.tangents()?;
    let (tb, _) = b.tangents()?;
    let g1 = (ta.as_vec() - tb.as_vec()).length() <= G1_TANGENTS;
    if let (Piece::Line { from, to: joint }, Piece::Line { to, .. }) = (*a, *b) {
        let chord = to - from;
        let length = chord.length();
        let (before, after) = (joint - from, to - joint);
        let off = before.cross(chord).length() / length;
        let along = before.dot(chord) > 0.0 && after.dot(chord) > 0.0;
        let size = [from, joint, to]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        let split = off <= ROUNDING * size;
        return (length > zone && along && (g1 || split)).then_some(Piece::Line { from, to });
    }
    if !g1 {
        return None;
    }
    match (*a, *b) {
        (
            Piece::Arc {
                centre: ca,
                axis: xa,
                start,
                angle: aa,
            },
            Piece::Arc {
                centre: cb,
                axis: xb,
                angle: ab,
                ..
            },
        ) if (ca - cb).length() <= zone
            && (xa.as_vec() - xb.as_vec()).length() <= G1_TANGENTS
            && aa + ab < std::f64::consts::TAU =>
        {
            Some(Piece::Arc {
                centre: ca,
                axis: xa,
                start,
                angle: aa + ab,
            })
        }
        _ => None,
    }
}

/// `path`, closed, with a corner, and started inside one of its pieces (its last and first
/// pieces the two halves of one, [`joined`]), with the profile in `plane` at its start:
/// restated from the first corner along it, with that piece joined and `plane` carried there
/// by the path's frame (as the sweep carries the profile). `None` for any other path.
///
/// # Errors
///
/// A [`Defect`] where the corner's station or frame does not place, or the restated path
/// does not build.
pub(super) fn restarted(
    path: &Path,
    plane: &Frame,
    res: Resolution,
) -> Result<Option<Restart>, MakeError> {
    let joints: Vec<(Piece, f64, bool)> = path
        .joints()
        .map(|(p, f, c)| (*p, f, c.is_some()))
        .collect();
    let n = joints.len();
    let corners = joints.iter().filter(|j| j.2).count();
    if n < 3 || corners == 0 || !path.is_closed(res) {
        return Ok(None);
    }
    let (Some(&(last, ..)), Some(&(head, ..))) = (joints.last(), joints.first()) else {
        return Ok(None);
    };
    let Some(whole) = joined(&last, &head, res.zone().mm()) else {
        return Ok(None);
    };
    // the first corner: the start of a piece other than the first
    let Some(first) = joints.iter().position(|j| j.2) else {
        return Ok(None);
    };
    let fraction = joints.get(first).map_or(0.0, |j| j.1);
    let mut pieces: Vec<Piece> = Vec::with_capacity(n - 1);
    pieces.extend(joints.iter().skip(first).take(n - 1 - first).map(|j| j.0));
    pieces.push(whole);
    pieces.extend(joints.iter().skip(1).take(first - 1).map(|j| j.0));
    let restated = path
        .alike(&pieces, res)
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let st =
        frames(path, &[Stop::At(fraction)]).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let st = st.first().ok_or(MakeError::Defect(Defect::Interval))?;
    let carried = Frame::new(
        st.at,
        st.turn.apply(plane.z().as_vec()),
        st.turn.apply(plane.x().as_vec()),
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    Ok(Some(Restart {
        path: restated,
        plane: carried,
        given: n,
        first,
        corners,
        start: fraction,
    }))
}

impl Restart {
    /// The given index of the restated path's piece `q`: the joined piece is the given
    /// path's last (its first is the other half).
    pub(super) fn piece(&self, q: usize) -> usize {
        let tail = self.given - 1 - self.first;
        match q.cmp(&tail) {
            Ordering::Less => self.first + q,
            Ordering::Equal => self.given - 1,
            Ordering::Greater => q - tail,
        }
    }

    /// The restated path's index of given piece `i`.
    fn of(&self, i: usize) -> usize {
        let tail = self.given - 1 - self.first;
        if i == 0 || i == self.given - 1 {
            tail
        } else if i >= self.first {
            i - self.first
        } else {
            tail + i
        }
    }

    /// The given path's number of the restated path's corner `k`: the restated path's
    /// closing corner is the given first, so every other is one on.
    fn corner(&self, k: usize) -> usize {
        (k + 1) % self.corners.max(1)
    }

    /// The given path's fraction of the restated path's fraction `f`: the restated path is
    /// the given one from `start` round, the same length.
    fn fraction(&self, f: f64) -> f64 {
        let g = f + self.start;
        if g >= 1.0 { g - 1.0 } else { g }
    }

    /// A frame error met along the restated path, its pieces and corners named as given.
    fn frame_error(&self, e: FrameError) -> FrameError {
        match e {
            FrameError::Gap { index, gap } => FrameError::Gap {
                index: self.piece(index),
                gap,
            },
            FrameError::DoublesBack { index } => FrameError::DoublesBack {
                index: self.piece(index),
            },
            FrameError::InPlane { index } => FrameError::InPlane {
                index: self.piece(index),
            },
            FrameError::HelixCrossing { index } => FrameError::HelixCrossing {
                index: self.piece(index),
            },
            FrameError::NoCorner(k) => FrameError::NoCorner(self.corner(k)),
            other => other,
        }
    }

    /// `e`, met sweeping the restated path, named by the given path's pieces, corners and
    /// fractions, as a sweep of the given path names them: the joined piece as the given
    /// path's last (its first is the other half), the restated closing corner as the given
    /// first, a fraction carried back round by where the restated path starts (a pair kept
    /// earlier first).
    pub(super) fn error(&self, e: MakeError) -> MakeError {
        match e {
            MakeError::Refused(r) => MakeError::Refused(match r {
                Refusal::Path(f) => Refusal::Path(self.frame_error(f)),
                Refusal::MitreCrossing { corner, cause } => Refusal::MitreCrossing {
                    corner: self.corner(corner),
                    cause,
                },
                Refusal::TightArc {
                    piece,
                    radius,
                    reach,
                } => Refusal::TightArc {
                    piece: self.piece(piece),
                    radius,
                    reach,
                },
                Refusal::MitresMeet { piece } => Refusal::MitresMeet {
                    piece: self.piece(piece),
                },
                Refusal::ShortPiece { piece, length } => Refusal::ShortPiece {
                    piece: self.piece(piece),
                    length,
                },
                Refusal::ArcTurn { piece, angle } => Refusal::ArcTurn {
                    piece: self.piece(piece),
                    angle,
                },
                Refusal::PiecesMeet { first, second, at } => {
                    super::walls::crossing::meet((self.piece(first), self.piece(second)), at)
                }
                Refusal::PiecesUndecided { first, second } => {
                    super::walls::crossing::undecided((self.piece(first), self.piece(second)))
                }
                Refusal::MeetsItself { first, second } => {
                    let (a, b) = (self.fraction(first), self.fraction(second));
                    Refusal::MeetsItself {
                        first: a.min(b),
                        second: a.max(b),
                    }
                }
                other => other,
            }),
            MakeError::Unsupported(u) => MakeError::Unsupported(match u {
                Unsupported::HelixPiece { piece } => Unsupported::HelixPiece {
                    piece: self.piece(piece),
                },
                Unsupported::CornerOnArc { corner } => Unsupported::CornerOnArc {
                    corner: self.corner(corner),
                },
                Unsupported::EndsWallLost { piece } => Unsupported::EndsWallLost {
                    piece: self.piece(piece),
                },
                Unsupported::CornerWallLost { piece } => Unsupported::CornerWallLost {
                    piece: self.piece(piece),
                },
                other => other,
            }),
            MakeError::Defect(d) => MakeError::Defect(match d {
                Defect::Station(f) => Defect::Station(self.frame_error(f)),
                Defect::CornerUnrun { corner } => Defect::CornerUnrun {
                    corner: self.corner(corner),
                },
                other => other,
            }),
            other => other,
        }
    }

    /// `faces`, made along the restated path, named by the given path's pieces and corners:
    /// both halves of the joined piece name its walls.
    pub(super) fn named(&self, mut faces: SweepFaces) -> SweepFaces {
        if faces.walls.len() == self.given - 1 {
            let walls = std::mem::take(&mut faces.walls);
            faces.walls = (0..self.given)
                .filter_map(|i| walls.get(self.of(i)).cloned())
                .collect();
        }
        for c in &mut faces.corners {
            c.piece = self.piece(c.piece);
        }
        faces.warnings = faces
            .warnings
            .into_iter()
            .map(|w| match w.kind {
                WarningKind::CornerNotMitred { corner } => Warning {
                    kind: WarningKind::CornerNotMitred {
                        corner: self.corner(corner),
                    },
                    ..w
                },
                _ => w,
            })
            .collect();
        faces
    }
}

#[cfg(test)]
mod tests {
    //! A refusal met along the restated path, named as the given path names it
    //! ([`Restart::error`]): the kinds the integration tests cannot reach on a closed path.

    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::vector3d::{Point3, Vec3};

    /// PF4125: a line split a hair past the zone from its start, far from the origin, is one
    /// line, though its short half's tangent is about 1e-7 off (rounding over 1e-5 mm, past
    /// the G1 rule); a real kink is not, its joint past the zone or within it
    /// (sweep-star-review-1: joining one moves the swept volume), nor a line going back.
    #[test]
    fn halves_of_a_line_are_one_line_by_where_their_joint_lies() {
        let zone = 1e-5;
        let o = Point3::new(3000.0, 2000.0, -4000.0);
        let d = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
        let (a, m, b) = (o, o + d * 1.000_01e-5, o + d * 5.0);
        let short = Piece::Line { from: a, to: m };
        let long = Piece::Line { from: m, to: b };
        assert_eq!(
            joined(&short, &long, zone),
            Some(Piece::Line { from: a, to: b })
        );
        // two lines of 2.5 turning 1e-5 at their joint: it lies 1.25e-5 off the ends' line
        let tip = a + d * 2.5;
        let side = d
            .cross(Vec3::new(0.0, 0.0, 1.0))
            .normalized()
            .unwrap()
            .as_vec();
        let first = Piece::Line { from: a, to: tip };
        let kinked = Piece::Line {
            from: tip,
            to: tip + (d + side * 1e-5) * 2.5,
        };
        assert_eq!(joined(&first, &kinked, zone), None);
        // turning 4e-6 instead: the joint lies 5e-6 off the ends' line, within the zone
        let slight = Piece::Line {
            from: tip,
            to: tip + (d + side * 4e-6) * 2.5,
        };
        assert_eq!(joined(&first, &slight, zone), None);
        let back = Piece::Line { from: tip, to: a };
        assert_eq!(joined(&first, &back, zone), None);
    }

    /// The square of side 10 in `y = 0`, started in the middle of its first side: given
    /// pieces `[after, side 1, side 2, side 3, before]`, restated `[side 1, side 2, side 3,
    /// side 0 whole]`, from given fraction 0.125.
    fn square_mid_side() -> Restart {
        let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
        let line = |from, to| Piece::Line { from, to };
        let pieces = [
            line(p(5.0, 0.0), p(10.0, 0.0)),
            line(p(10.0, 0.0), p(10.0, 10.0)),
            line(p(10.0, 10.0), p(0.0, 10.0)),
            line(p(0.0, 10.0), p(0.0, 0.0)),
            line(p(0.0, 0.0), p(5.0, 0.0)),
        ];
        let res = Resolution::DEFAULT;
        let path = Path::new(&pieces, res).unwrap();
        let plane = Frame::new(
            p(5.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        restarted(&path, &plane, res).unwrap().unwrap()
    }

    #[test]
    fn corners_pieces_and_fractions_are_named_as_given() {
        let r = square_mid_side();
        assert_eq!(r.path.joints().count(), 4);
        // restated corner 0 starts side 2 (given corner 1); 2 starts the joined side (given
        // 3, the start of the half before the split); the closing corner 3 starts side 1
        // (given 0)
        for (k, want) in [(0, 1), (2, 3), (3, 0)] {
            assert_eq!(
                r.error(MakeError::Unsupported(Unsupported::CornerOnArc {
                    corner: k
                })),
                MakeError::Unsupported(Unsupported::CornerOnArc { corner: want }),
            );
            assert_eq!(
                r.error(MakeError::Defect(Defect::CornerUnrun { corner: k })),
                MakeError::Defect(Defect::CornerUnrun { corner: want }),
            );
            assert_eq!(
                r.error(MakeError::Refused(Refusal::Path(FrameError::NoCorner(k)))),
                MakeError::Refused(Refusal::Path(FrameError::NoCorner(want))),
            );
        }
        // restated side 1 is given piece 1; the joined side, the given path's last piece
        for (q, want) in [(0, 1), (2, 3), (3, 4)] {
            assert_eq!(
                r.error(MakeError::Unsupported(Unsupported::CornerWallLost {
                    piece: q
                })),
                MakeError::Unsupported(Unsupported::CornerWallLost { piece: want }),
            );
            assert_eq!(
                r.error(MakeError::Unsupported(Unsupported::EndsWallLost {
                    piece: q
                })),
                MakeError::Unsupported(Unsupported::EndsWallLost { piece: want }),
            );
            assert_eq!(
                r.error(MakeError::Refused(Refusal::ShortPiece {
                    piece: q,
                    length: 1.0
                })),
                MakeError::Refused(Refusal::ShortPiece {
                    piece: want,
                    length: 1.0
                }),
            );
            assert_eq!(
                r.error(MakeError::Defect(Defect::Station(
                    FrameError::DoublesBack { index: q }
                ))),
                MakeError::Defect(Defect::Station(FrameError::DoublesBack { index: want })),
            );
        }
        // fractions carried back round by the given 0.125, the pair kept in order
        let MakeError::Refused(Refusal::MeetsItself { first, second }) =
            r.error(MakeError::Refused(Refusal::MeetsItself {
                first: 0.5,
                second: 0.9,
            }))
        else {
            panic!("MeetsItself");
        };
        assert!((first - 0.025).abs() <= 1e-15 && (second - 0.625).abs() <= 1e-15);
        // a refusal that names nothing along the path is as it was
        let e = MakeError::Refused(Refusal::ClosedTurned { off: 1.0 });
        assert_eq!(r.error(e.clone()), e);
    }
}
