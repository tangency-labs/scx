// Written for solidcorex. Apache-2.0.
//! How thick the film between two NURBS faces read as one place is, proved (row PF6815).
//!
//! No closed form bounds two nets ([`crate::guard::pair_depth`] reads the other kinds), and
//! two whole faces overhang each other, so neither's distance from the other's surface says
//! anything of the film. What the build makes one place are draft pieces: the imprint has cut
//! both faces at each other's edges, seams included, and the classification read each piece
//! on its partner. So a film is bounded piece against piece, before the selection removes
//! any:
//!
//! - **Matched pieces.** A piece of `a`'s face read on `b`'s and one of `b`'s read on `a`'s
//!   are matched where their rims are the same draft edges, loop for loop, in one cyclic
//!   order and one sense (turned over for opposite normals, so that both lie on one side of
//!   every edge). A rim the imprint missed on one side (a hole, an overhang) leaves them
//!   unmatched. A piece with no rim, or using an edge or a vertex twice (a closed wall's
//!   seam), says too little by its rim and is left unmatched, as is one of two alike.
//! - **Both ways.** Every point of either piece is proved within the resolution of the other
//!   piece itself, its trim included ([`SheetCover`]); the film is the larger. One way alone
//!   would miss a spike narrower than the bound.
//!
//! **Whether there is one.** The bound is only from above, and may stand far over a film of
//! nothing (PF8353: 9.8e-6 proved of one ellipse's wall parted at other edges, 1e-15 apart). So
//! it says how thick a film may be, never that there is one: that is read at points inside the
//! pieces ([`stand_apart`]) and where the guard asks. Nets that stand apart at none of them by
//! more than the feet's rounding are taken as in contact, as any two faces of one place. That
//! no film is there is then sampled, not proved: where the bound is over the rounding the
//! result owes it ([`scx_num::cert::Owed::FilmReadApart`], [`NetFilms::open`]).
//!
//! A film answers only for its own pieces ([`NetFilms`]): asked at an edge, a point or a
//! piece, never for a pair of faces. What is not proved stays as thick as it may be, and the
//! guard refuses it as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, Face, FaceId, UseGeom, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{CoverError, SheetCover, Surface};

use crate::cells::{Labels, Rule};
use crate::classify::Classes;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::{Coincidence, FaceFace};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

pub(crate) type Piece<'a> = Face<'a, scx_brep::Drafting<'a>>;

/// The film between one matched pair of pieces.
#[derive(Debug, Clone)]
struct NetFilm {
    /// `a`'s face, then `b`'s.
    faces: [FaceId; 2],
    /// Their matched pieces.
    pieces: [FaceId; 2],
    /// The points the guard asks the pair at ([`crate::guard::coincident_at`]) in `a`'s
    /// piece or on its rim that a box of the cover holds ([`SheetCover::holds`]).
    points: Vec<Point3>,
    /// The largest distance of either piece from the other, proved.
    bound: f64,
    /// Whether the pieces were read apart somewhere inside them ([`stand_apart`]).
    apart: bool,
    /// Whether the bound is over the feet's rounding: more than contact is not ruled out.
    loose: bool,
}

/// What is proved of the film a place of a pair is on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NetRead {
    /// How thick it is at most, over all the pair's matched pieces.
    pub(crate) bound: f64,
    /// Whether the pair was read apart inside any of them: a film, not a contact.
    pub(crate) apart: bool,
}

/// The films proved between matched pieces of coincident NURBS faces (module docs).
#[derive(Debug, Clone, Default)]
pub(crate) struct NetFilms {
    films: Vec<NetFilm>,
    /// For each pair with a film, the edges both its faces have a piece of one place on, all
    /// of it matched, for the pieces using that edge: elsewhere the pair may part unproved.
    edges: BTreeMap<[FaceId; 2], BTreeSet<EdgeId>>,
    /// The pairs that may hold a film the build leaves out ([`crate::guard::leaves_out`]) with
    /// no more than an upper bound to say how thick: over the feet's rounding on some piece.
    open: BTreeSet<[FaceId; 2]>,
    /// The draft edge of each stage-4 lying piece ([`Imprint::lying`]), where a film is held.
    lying: Vec<Option<EdgeId>>,
}

impl NetFilms {
    /// The film of `faces` along the lying piece `i` of [`FaceFace::lying`]: the largest of the pair's films, where
    /// every piece the pair could stand apart between there is matched.
    pub(crate) fn at_lying(&self, faces: [FaceId; 2], i: usize) -> Option<NetRead> {
        let e = (*self.lying.get(i)?)?;
        self.edges
            .get(&faces)
            .is_some_and(|es| es.contains(&e))
            .then(|| self.of(faces))
    }

    /// The film of `faces` at `p`, one of the points the guard asks the pair at.
    pub(crate) fn at_point(&self, faces: [FaceId; 2], p: Point3) -> Option<NetRead> {
        self.films
            .iter()
            .any(|f| f.faces == faces && f.points.contains(&p))
            .then(|| self.of(faces))
    }

    /// The pairs that may hold a film left out, whatever the guard read of them: each is said by
    /// a removal recorded over all it shares, or owed.
    pub(crate) fn open(&self) -> impl Iterator<Item = [FaceId; 2]> + '_ {
        self.open.iter().copied()
    }

    /// The film between the piece `f` of one operand and the other's face `g`.
    pub(crate) fn of_piece(&self, side: Side, f: FaceId, g: FaceId) -> Option<f64> {
        let (own, other) = match side {
            Side::A => (0, 1),
            Side::B => (1, 0),
        };
        self.films
            .iter()
            .find(|x| x.pieces.get(own) == Some(&f) && x.faces.get(other) == Some(&g))
            .map(|x| x.bound)
    }

    /// The film between the piece `f` of one operand and the piece it is matched with.
    pub(crate) fn own(&self, side: Side, f: FaceId) -> Option<f64> {
        let own = match side {
            Side::A => 0,
            Side::B => 1,
        };
        self.films
            .iter()
            .find(|x| x.pieces.get(own) == Some(&f))
            .map(|x| x.bound)
    }

    /// The largest film of the pair's matched pieces: what its kept edges are recorded off by.
    fn of(&self, faces: [FaceId; 2]) -> NetRead {
        let none = NetRead {
            bound: 0.0,
            apart: false,
        };
        self.films
            .iter()
            .filter(|f| f.faces == faces)
            .fold(none, |m, f| NetRead {
                bound: m.bound.max(f.bound),
                apart: m.apart || f.apart,
            })
    }
}

/// Reads the films of `ff`'s coincident pairs of two nets where the selection could lose a
/// wall between them ([`crate::guard::may_lose`]), from the draft before it drops a piece.
///
/// # Errors
///
/// The budget's end and the operation's stop; a search's defect.
// perf: for a coincident pair of two unlike nets the selection could lose a wall between, one
// foot and one cover per matched piece each way (31 to 65 boxes at 1e-8 apart, at most 4096).
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
pub(crate) fn net_films(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetFilms, BooleanError> {
    let mut out = NetFilms::default();
    let mut seen = BTreeSet::new();
    for c in &ff.coincident {
        let (Some(fa), Some(fb)) = (ops.a.face(c.faces[0]), ops.b.face(c.faces[1])) else {
            continue;
        };
        let nets = matches!(
            (fa.surface(), fb.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        );
        if !nets
            || fa.surface() == fb.surface()
            || !seen.insert(c.faces)
            || !crate::guard::may_lose(ops, c.faces, rule, labels)?
        {
            continue;
        }
        let before = out.films.len();
        pair_films(ops, m, cls, c, &mut out, budget, stop)?;
        let loose = out.films.iter().skip(before).any(|f| f.loose);
        let mut ways = ff.coincident.iter().filter(|x| x.faces == c.faces);
        if loose
            && ways.try_fold(false, |any, x| {
                Ok::<_, BooleanError>(
                    any || crate::guard::leaves_out(ops, x.faces, x.same, rule, labels)?,
                )
            })?
        {
            out.open.insert(c.faces);
        }
    }
    if !out.films.is_empty() {
        out.lying.clone_from(&m.lying);
    }
    Ok(out)
}

/// The films of one pair's matched pieces, added to `out`.
fn pair_films(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    c: &Coincidence,
    out: &mut NetFilms,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let [fa, fb] = c.faces;
    let (Some(whole_a), Some(whole_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return Ok(());
    };
    let whole = [whole_a, whole_b];
    let read = |side: Side, of: FaceId, on: FaceId| -> Vec<FaceId> {
        let all = m.pieces.get(&(side, of)).into_iter().flatten();
        all.copied()
            .filter(|p| cls.read_on.get(p) == Some(&on))
            .collect()
    };
    let rims = |pieces: Vec<FaceId>, turned: bool| -> Vec<(FaceId, Option<Rim>)> {
        pieces
            .into_iter()
            .map(|p| (p, m.draft.face(p).and_then(|f| rim(f, turned))))
            .collect()
    };
    let of_a = rims(read(Side::A, fa, fb), false);
    let of_b = rims(read(Side::B, fb, fa), !c.same);
    let zone = ops.a.resolution().zone().mm();
    // Every piece read on the partner is matched, or the pair has no film at all: what is
    // proved of one place says nothing of the wall at another.
    let mut mates = Vec::with_capacity(of_a.len());
    for (pa, ra) in &of_a {
        let alike = |x: &&(FaceId, Option<Rim>)| ra.is_some() && x.1 == *ra;
        let mut found = of_b.iter().filter(alike);
        let (Some(&(pb, _)), None, 1) = (
            found.next(),
            found.next(),
            of_a.iter().filter(alike).count(),
        ) else {
            return Ok(());
        };
        mates.push([*pa, pb]);
    }
    if mates.is_empty() || mates.len() != of_b.len() {
        return Ok(());
    }
    let mut found = Vec::with_capacity(mates.len());
    for pieces in mates {
        stop.check()?;
        let [Some(a), Some(b)] = pieces.map(|p| m.draft.face(p)) else {
            return Ok(());
        };
        let Some(covers) = apart([(a, fa), (b, fb)], zone, budget, stop)? else {
            return Ok(());
        };
        // Near the rim the trim's test does not tell in from out: only a point a box of the
        // cover holds is proved, and any other is left unanswered.
        let points = crate::guard::coincident_at(c, false)
            .into_iter()
            .filter(|&uv| {
                a.contains_uv(uv).is_some_and(|x| x != UvSide::Outside) && covers.a.holds(uv)
            })
            .map(|uv| a.surface().point(uv))
            .collect();
        // One piece read apart makes the pair a film: the rest need no reading.
        let open =
            found.iter().any(|f: &NetFilm| f.apart) || stand_apart([a, b], whole, budget, stop)?;
        let bound = covers.bound();
        let middle = enclosure(a).map(|uv| a.surface().point(uv.mid()));
        let loose = middle.is_none_or(|p| bound > crate::guard::feet_rounding(whole, p));
        found.push(NetFilm {
            faces: c.faces,
            pieces,
            points,
            bound,
            apart: open,
            loose,
        });
    }
    // An edge both faces have an unmatched piece on: the pair may stand apart beside it by
    // more than was read.
    let edges = |side: Side, of: FaceId, k: usize| {
        let (mut matched, mut bare) = (BTreeSet::new(), BTreeSet::new());
        for &p in m.pieces.get(&(side, of)).into_iter().flatten() {
            let to = if found.iter().any(|f| f.pieces.get(k) == Some(&p)) {
                &mut matched
            } else {
                &mut bare
            };
            if let Some(f) = m.draft.face(p) {
                to.extend(f.uses().map(|u| u.record().edge));
            }
        }
        (matched, bare)
    };
    let ((on_a, bare_a), (on_b, bare_b)) = (edges(Side::A, fa, 0), edges(Side::B, fb, 1));
    let proved = on_a
        .intersection(&on_b)
        .copied()
        .filter(|e| !(bare_a.contains(e) && bare_b.contains(e)))
        .collect();
    out.edges.insert(c.faces, proved);
    out.films.extend(found);
    Ok(())
}

/// A piece's rim: each loop's edges with their senses in order, from its least edge, the
/// loops ascending.
pub(crate) type Rim = Vec<Vec<(EdgeId, bool)>>;

/// The rim of `f`, `turned` over as seen from its other side: its loops run backwards, each
/// edge used the other way. `None` for one that does not tell its piece alone: no loop, an
/// edge or a vertex used twice, an edge that is a point.
pub(crate) fn rim(f: Piece<'_>, turned: bool) -> Option<Rim> {
    let (mut edges, mut ends) = (BTreeSet::new(), BTreeSet::new());
    let mut out = Rim::new();
    for l in f.loops() {
        let mut walk = Vec::new();
        for u in l.uses() {
            let e = u.record().edge;
            let whole = edges.insert(e) && ends.insert(u.start()?.id());
            if !whole {
                return None;
            }
            walk.push((e, (u.record().sense == Sense::Forward) != turned));
        }
        if turned {
            walk.reverse();
        }
        let first = walk.iter().enumerate().min_by_key(|(_, (e, _))| *e)?.0;
        walk.rotate_left(first);
        out.push(walk);
    }
    out.sort_unstable();
    (!out.is_empty()).then_some(out)
}

/// Two matched pieces, each covered against the other.
#[derive(Debug)]
pub(crate) struct Covers<'a> {
    /// `a`'s piece against `b`'s.
    pub(crate) a: SheetCover<'a>,
    /// `b`'s against `a`'s.
    b: SheetCover<'a>,
}

impl Covers<'_> {
    /// The largest distance of either piece from the other, proved.
    pub(crate) fn bound(&self) -> f64 {
        self.a.bound().max(self.b.bound())
    }
}

/// The two pieces, each with its operand's face, proved at most `aim` from each other both
/// ways; tightened once both are proved. `None` where one is not.
pub(crate) fn apart<'a>(
    pieces: [(Piece<'a>, FaceId); 2],
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Covers<'a>>, BooleanError> {
    let [a, b] = pieces;
    if [a.0, b.0].into_iter().any(|f| !can_be_covered(f, aim)) {
        return Ok(None);
    }
    let ways = [(a, b, Side::B), (b, a, Side::A)];
    let mut sides = [
        (a.0.cell_sides(), b.0.cell_sides()),
        (b.0.cell_sides(), a.0.cell_sides()),
    ];
    let mut covers = Vec::with_capacity(2);
    for (((s, _), (g, of), side), (own, partner)) in ways.into_iter().zip(&mut sides) {
        let (Some(uv), Some(window)) = (enclosure(s), enclosure(g)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let near = g
            .surface()
            .invert(
                s.surface().point(uv.mid()),
                None,
                Some(&window),
                budget,
                stop,
            )
            .map_err(|e| BooleanError::of_surface(e, side.operand(), of, NurbsSite::SurfaceFoot))?
            .into_foot()
            .at;
        let cover = SheetCover::prove(
            s.surface(),
            (uv, near),
            g.surface(),
            aim,
            &mut |x| told(own.side_of(*x)),
            &mut |x| told(partner.side_of(*x)),
            budget,
            stop,
        )
        .map_err(cover_error)?;
        let Some(cover) = cover else {
            return Ok(None);
        };
        covers.push(cover);
    }
    for (cover, (own, partner)) in covers.iter_mut().zip(&mut sides) {
        cover
            .tighten(
                TIGHT * aim,
                &mut |x| told(own.side_of(*x)),
                &mut |x| told(partner.side_of(*x)),
                budget,
                stop,
            )
            .map_err(cover_error)?;
    }
    let mut covers = covers.into_iter();
    Ok(covers
        .next()
        .zip(covers.next())
        .map(|(a, b)| Covers { a, b }))
}

/// Whether the piece of `a` stands off the piece of `b`'s net anywhere it is read, by more
/// than the feet's rounding ([`crate::guard::feet_rounding`]), along its own normal.
///
/// It is read inside every span of `a`'s net at one point more than the degree each way, so
/// two walls that touch along their rims and open between are read apart. That it does stand
/// off is read; that it does not is a sample, no proof: `b`'s own knots are not read, and a
/// point outside the trim is not, so a bump of `b`'s between the points passes as contact. No
/// more than the pieces' proved bound is so passed over, and the result owes the proof that
/// nothing is ([`NetFilms::open`]).
// perf: one foot per point until one stands apart, on a pair whose cover is proved: 6 to a span
// of an extruded conic, 8 of a cubic; all of them only for two walls in contact.
pub(crate) fn stand_apart(
    [a, b]: [Piece<'_>; 2],
    faces: [Face<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Surface::Nurbs(net), Some(uv), Some(window)) = (a.surface(), enclosure(a), enclosure(b))
    else {
        return Ok(false);
    };
    let along = |axis: ParamAxis, lo: f64, hi: f64| -> Vec<f64> {
        let mut cuts = vec![lo];
        cuts.extend(net.knots(axis).iter().filter(|&&k| k > lo && k < hi));
        cuts.push(hi);
        cuts.dedup();
        let count = net.degree(axis) + 1;
        let share = 1.0 / f64::from(u32::try_from(count).unwrap_or(u32::MAX));
        (cuts.iter().zip(cuts.iter().skip(1)))
            .flat_map(|(&k0, &k1)| {
                (0..count).scan(0.5 * share, move |s, _| {
                    let at = k0 + (k1 - k0) * *s;
                    *s += share;
                    Some(at)
                })
            })
            .collect()
    };
    let us = along(ParamAxis::U, uv.x_min(), uv.x_max());
    let vs = along(ParamAxis::V, uv.y_min(), uv.y_max());
    for (&u, &v) in us.iter().flat_map(|u| vs.iter().map(move |v| (u, v))) {
        stop.check()?;
        let at = Point2::new(u, v);
        if a.contains_uv(at) != Some(UvSide::Inside) {
            continue;
        }
        let Some(n) = a.surface().normal(at, [Approach::Above; 2]) else {
            continue;
        };
        let p = a.surface().point(at);
        budget.charge(1)?;
        let foot = (b.surface())
            .invert(p, None, Some(&window), budget, stop)
            .map_err(|e| {
                BooleanError::of_surface(
                    e,
                    Side::B.operand(),
                    faces[1].id(),
                    NurbsSite::SurfaceFoot,
                )
            })?
            .into_foot()
            .point;
        if (foot - p).dot(n.as_vec()).abs() > crate::guard::feet_rounding(faces, p) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a cover's boxes can follow the rim of `f` at all. A box over the rim is evidence
/// only where its image passes the partner's rim by no more than `aim`, and boxes are halved
/// from the piece's own box: a rim along a side of that box asks for none more, and any other
/// (a curved trim, a slanted one, a hole's) for a step per `aim` of its length, or of how far
/// it stands from that side where that is less. A piece whose rim takes more steps than a
/// cover has reads is not begun: its film stays as thick as it may be, as at the cap. The
/// steps are an estimate, read from the partials at each pcurve's middle: they decline a proof
/// and never stand for one.
// perf: without this a round notch spent both covers' caps, 4G instructions, for no answer.
fn can_be_covered(f: Piece<'_>, aim: f64) -> bool {
    let Some(whole) = enclosure(f) else {
        return false;
    };
    let mut steps = 0.0;
    for u in f.uses() {
        let UseGeom::Pcurve { curve, interval } = &u.record().geom else {
            continue;
        };
        let Some(over) = curve.extent_over(interval.min(), interval.max(), PCURVE_EXTENT) else {
            return false;
        };
        let jet = f.surface().jet::<1>(over.mid(), [Approach::Above; 2]);
        let (Some(du), Some(dv)) = (jet.get(1, 0), jet.get(0, 1)) else {
            return false;
        };
        let (du, dv) = (du.length(), dv.length());
        let run = (over.x_length() * du).max(over.y_length() * dv);
        let off = [
            (over.x_max() - whole.x_min()) * du,
            (whole.x_max() - over.x_min()) * du,
            (over.y_max() - whole.y_min()) * dv,
            (whole.y_max() - over.y_min()) * dv,
        ];
        steps += off.into_iter().fold(run, f64::min) / aim;
    }
    steps <= f64::from(SheetCover::MAX_READS)
}

/// How closely a pcurve's extent is read for [`can_be_covered`].
const PCURVE_EXTENT: f64 = 1e-12;

/// A bound this small a part of the resolution is not tightened further.
const TIGHT: f64 = 0.01;

fn enclosure(f: Piece<'_>) -> Option<Extent2d> {
    f.uv_enclosure().or_else(|| f.uv_box())
}

/// A box proved in the piece (`true`) or off it (`false`); `None` for one that may meet its
/// rim or is not told.
fn told(side: Option<UvSide>) -> Option<bool> {
    match side? {
        UvSide::Inside => Some(true),
        UvSide::Outside => Some(false),
        UvSide::Near => None,
    }
}

fn cover_error(e: CoverError) -> BooleanError {
    match e {
        CoverError::Exhausted(x) => x.into(),
        CoverError::Stopped(x) => x.into(),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// A film proved at one place of a pair answers for its own pieces, edges and points: not
    /// for another piece of the same two faces, another edge between them or another point.
    #[test]
    fn a_film_does_not_answer_for_another_place_of_its_pair() {
        let doc = scx_brep::Document::default();
        let mm = scx_num::units::Length::from_mm;
        let one = mm(1.0);
        let at = &scx_num::frame::Frame::WORLD;
        let body = scx_testkit::bodies::made::block(at, [one; 3], &doc)
            .unwrap()
            .body;
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let &[fa, fb, pa, pb, other, ..] = ids.as_slice() else {
            panic!("a block's faces")
        };
        let here = Point3::new(0.5, 0.0, 0.0);
        let faces = [fa, fb];
        let films = NetFilms {
            films: vec![NetFilm {
                faces,
                pieces: [pa, pb],
                points: vec![here],
                bound: 1e-7,
                apart: true,
                loose: true,
            }],
            edges: BTreeMap::from([(faces, BTreeSet::from([edges[0]]))]),
            open: BTreeSet::new(),
            lying: vec![Some(edges[0]), Some(edges[1]), None],
        };
        let read = Some(NetRead {
            bound: 1e-7,
            apart: true,
        });
        assert_eq!(
            [0, 1, 2, 3].map(|i| films.at_lying(faces, i)),
            [read, None, None, None]
        );
        assert_eq!(films.at_point(faces, here), read);
        assert_eq!(films.at_point(faces, Point3::ORIGIN), None);
        assert_eq!(films.of_piece(Side::A, pa, fb), Some(1e-7));
        assert_eq!(films.of_piece(Side::B, pb, fa), Some(1e-7));
        assert_eq!(films.of_piece(Side::A, other, fb), None);
        assert_eq!(films.own(Side::A, pa), Some(1e-7));
        assert_eq!(films.own(Side::A, pb), None);
        assert_eq!(films.of_piece(Side::A, pa, other), None);
    }
}
