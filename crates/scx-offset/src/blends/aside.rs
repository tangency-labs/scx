// Written for solidcorex. Apache-2.0.
//! The blends that stopped square beside what an edit changes (row `PF9234`, Brett D166).
//!
//! A blend that stops where the part goes on leaves a flat face there ([`scx_blend::square_ends`]).
//! Where that face stands on a face the edit moves, or on a round that follows it, the edge the blend
//! was made on ends somewhere else after the edit, and the round's own rail is parted by the flat. So
//! such a blend is taken off with its flat before anything else, the edit is made on the body without
//! it, and the blend is made again on what became of its edge, as if it had been made after the
//! edit. One on a face that is edited itself follows by the ordinary route, but for a round whose
//! flat parts the rail of a round that follows too: the block's rim beside its rounded upright
//! edge, its side moved. The upright round is read only with the rim off.
//!
//! Decided up front, from the body alone.

use std::collections::BTreeSet;

use scx_blend::{Chamfer, MixedPatch, SquareEnd};
use scx_brep::op::{Cx, Done, OwedMark, Report};
use scx_brep::{Brep, FaceId};
use scx_local::Offsetting;
use scx_local::blend::{Identified, Recognised};
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use crate::read_nets::OwnSurfaces;

use super::{
    AskSize, BlendWhy, Carried, OffsetError, Relied, Route, flat_end, identified, rebuild, stored,
};

/// The blends taken off before an edit, and the body without them.
#[derive(Debug)]
pub(crate) struct Aside {
    carried: Vec<Carried>,
    sharp: Done<scx_local::Deleted>,
    /// The own surfaces of the body's faces read on nets.
    own: OwnSurfaces,
    /// A foot among them that the edit brings a corner in under ([`super::over`]): left on, it would hang.
    hangs: Option<FaceId>,
}

impl Aside {
    /// The blends that stopped square beside the faces `picks` of `body` and what follows them, off
    /// it; `None` where there are none. Those of `named` are the caller's to carry. Refused where one
    /// hides a round that follows and is itself not read as a blend of its own.
    pub(crate) fn off(
        body: &Brep,
        picks: &[FaceId],
        named: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        Self::off_read(body, &OwnSurfaces::new(), picks, named, cx)
    }

    /// [`Aside::off`] of a body some of whose faces are read on nets, `own` their own surfaces.
    pub(super) fn off_read(
        body: &Brep,
        own: &OwnSurfaces,
        picks: &[FaceId],
        named: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        let carried = beside(body, own, picks, named, cx)?;
        if carried.is_empty() {
            return Ok(None);
        }
        let mut ends = cx.budget();
        let gone = flat_end::with(body, &carried, &mut ends, cx)?;
        let mut sharp =
            scx_local::delete_faces_before_gate(body, &gone, cx).map_err(OffsetError::Local)?;
        // told with what is made of it
        sharp.report = sharp.report.plus_work(ends.used());
        Ok(Some(Self {
            carried,
            sharp,
            own: own.clone(),
            hangs: None,
        }))
    }

    /// The blends `last` of `body`, off it: what is read to come off first and go back last
    /// ([`super::behind`], [`super::over`]). `hangs` is the one that a refusal to take it off or to put
    /// it back names.
    pub(super) fn over(
        body: &Brep,
        own: &OwnSurfaces,
        last: Vec<Carried>,
        hangs: Option<FaceId>,
        cx: &mut Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let mark = cx.scratch.owed_mark();
        let mut ends = cx.budget();
        let gone = flat_end::with(body, &last, &mut ends, cx)?;
        let mut sharp = scx_local::delete_before_gate(body, &gone, cx)
            .map_err(|e| hanging(hangs, OffsetError::Local(e)))?;
        // told with what is made of it
        sharp.report = sharp.report.plus_work(ends.used());
        sharp.settle(cx.scratch, mark);
        Ok(Self {
            carried: last,
            sharp,
            own: own.clone(),
            hangs,
        })
    }

    /// What was read before they came off, since `mark`, is owed with them.
    pub(super) fn settle(&mut self, mark: OwedMark, cx: &mut Cx<'_>) {
        self.sharp.settle(cx.scratch, mark);
    }

    /// The body without them.
    pub(crate) const fn body(&self) -> &Brep {
        &self.sharp.body
    }

    /// What it took to take them off, as [`Aside::back`] tells it.
    pub(super) const fn report(&self) -> &Report<scx_local::Deleted> {
        &self.sharp.report
    }

    /// Leaves that work out of what [`Aside::back`] tells, for a caller that has it on its own balance.
    pub(super) const fn paid(&mut self) {
        let Report { work, .. } = &mut self.sharp.report;
        *work = 0;
    }

    /// The faces taken off, each blend with its supports.
    pub(super) fn carried(&self) -> &[Carried] {
        &self.carried
    }

    /// [`Relied::hold_whole`] of `done`, the finished edit of [`Aside::back`], for what was relied on
    /// in the body without them.
    pub(crate) fn hold<K>(
        &self,
        relied: Vec<Relied>,
        noted: &mut Vec<Relied>,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        Relied::hold_whole(relied, &self.sharp.changes.faces, noted, done, cx)
    }

    /// `edit` of the body without them, and the blends made again on it. A refusal of the edit's own stands.
    pub(crate) fn back<K>(
        &self,
        body: &Brep,
        offsetting: Offsetting<'_>,
        cx: &mut Cx<'_>,
        edit: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
    ) -> Result<Done<K>, OffsetError> {
        let mark = cx.scratch.owed_mark();
        let laid = (&[][..], offsetting, MixedPatch::Current);
        let sharp = self.sharp.clone().kind();
        let mut edited = true;
        let step = |b: &Brep, cx: &mut Cx<'_>| {
            let made = edit(b, cx);
            edited = made.is_ok();
            made
        };
        let done = rebuild(body, &self.own, &self.carried, sharp, laid, cx, step);
        let mut done = done.map_err(|e| if edited { hanging(self.hangs, e) } else { e })?;
        done.settle(cx.scratch, mark);
        Ok(done)
    }
}

/// `e`, or where the foot `hangs` would be left hanging by it the refusal that names the foot.
fn hanging(hangs: Option<FaceId>, e: OffsetError) -> OffsetError {
    match hangs {
        Some(foot) if !e.spent() => super::unsupported(foot, BlendWhy::Hanging),
        _ => e,
    }
}

/// The faces across the edges of `f`.
fn across(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    let uses = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
    uses.flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|&g| g != f)
        .collect()
}

fn beside(
    body: &Brep,
    surfaces: &OwnSurfaces,
    picks: &[FaceId],
    named: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let flat = |f: FaceId| body.face(f).is_some_and(|x| x.outward_flat().is_some());
    // what the edit changes: the picks, and the rounds beside them
    let mut changed: BTreeSet<FaceId> = picks.iter().copied().collect();
    for &p in picks {
        changed.extend(across(body, p).into_iter().filter(|&f| !flat(f)));
    }
    let mut ends: BTreeSet<FaceId> = BTreeSet::new();
    for &f in &changed {
        ends.extend(across(body, f).into_iter().filter(|&g| flat(g)));
    }
    let mut out: Vec<Carried> = Vec::new();
    for face in ends.into_iter().filter(|f| !picks.contains(f)) {
        let mut budget = cx.budget();
        let read = scx_blend::square_end_at(body, face, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        let Some(end) = read.map_err(flat_end::spent)? else {
            continue;
        };
        let own = |f: &FaceId| *f == end.blend || end.over == Some(*f);
        if picks.iter().any(own)
            || named.contains(&end.blend)
            || out.iter().any(|c| c.face == end.blend)
        {
            continue;
        }
        let on = |f: &FaceId| end.supports.contains(f);
        let follows = |f: &FaceId| changed.contains(f) && !picks.contains(f);
        if picks.iter().any(on) {
            // on a face edited itself: only a round, and only where a round that follows is parted
            let plane = body
                .face(end.blend)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)));
            if plane
                || end.supports.iter().any(follows)
                || !flat_end::rounds_at(body, &end).iter().any(follows)
            {
                continue;
            }
        } else if changed.iter().any(|f| own(f) || on(f)) {
            continue;
        }
        match carry(body, surfaces, &end, cx)? {
            Some(c) => out.push(c),
            // The flat hides the round that follows, which would be left behind: one of two rims
            // wider than the upright round between them, joined where they pass it.
            None if flat_end::rounds_at(body, &end).iter().any(follows) => {
                return Err(super::unsupported(end.blend, BlendWhy::Chain));
            }
            None => {}
        }
    }
    Ok(out)
}

/// The blend whose last piece before its square end the face of `c` is ([`SquareEnd::over`]); `None`
/// where it is none.
pub(super) fn piece_of(
    body: &Brep,
    surfaces: &OwnSurfaces,
    c: &Carried,
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let four = |f: scx_brep::Face<'_>| f.uses().take(5).count() == 4;
    if c.supports[0] == c.supports[1] || !body.face(c.face).is_some_and(four) {
        return Ok(None);
    }
    for face in across(body, c.face) {
        if c.supports.contains(&face) {
            continue;
        }
        let mut budget = cx.budget();
        let read = scx_blend::square_end_at(body, face, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        if let Some(end) = read.map_err(flat_end::spent)?
            && end.over == Some(c.face)
        {
            return carry(body, surfaces, &end, cx);
        }
    }
    Ok(None)
}

/// The blend that stops in `end`, as it is made again; `None` where it is not read as one.
fn carry(
    body: &Brep,
    surfaces: &OwnSurfaces,
    end: &SquareEnd,
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let Some(face) = body.face(end.blend) else {
        return Ok(None);
    };
    let mut supports = end.supports;
    let (size, section) = match face.surface() {
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => match stored(body, surfaces, end.blend, b)? {
                Some((on, size, section)) => {
                    supports = on;
                    (size, section)
                }
                None => return Ok(None),
            },
            _ => return Ok(None),
        },
        Surface::Cylinder(c) => (AskSize::Radius(c.radius()), Section::Circle),
        Surface::Torus(t) => (AskSize::Radius(t.minor()), Section::Circle),
        Surface::Plane(_) => {
            let on_plane = |f: FaceId| {
                body.face(f)
                    .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
            };
            if !supports.into_iter().all(on_plane) {
                return Ok(None);
            }
            (AskSize::Chamfer(setbacks(body, end)), Section::Chord)
        }
        _ => return Ok(None),
    };
    // a cylinder or a torus is a round only where it is tangent to both, and alone
    if section == Section::Circle && !matches!(face.surface(), Surface::Procedural(_)) {
        let chain = match identified(body, end.blend, cx)? {
            Recognised::Found(chain) if !matches!(chain.how(), Identified::Sampled) => chain,
            _ => return Ok(None),
        };
        if chain.faces() != [end.blend] {
            return Ok(None);
        }
    }
    Ok(Some(Carried {
        face: end.blend,
        supports,
        size,
        section,
        route: Route::Reblend,
        linked: false,
        picked: false,
        stretches: None,
    }))
}

/// The setbacks of the plane chamfer that stops in `end`: equal within the resolution, or one along
/// each support.
fn setbacks(body: &Brep, end: &SquareEnd) -> Chamfer {
    let [first, second] = end.setbacks;
    if (first - second).abs() <= body.resolution().zone().mm() {
        Chamfer::Equal(Length::from_mm(first))
    } else {
        Chamfer::Distances {
            first: Length::from_mm(first),
            second: Length::from_mm(second),
            along: end.supports[0],
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::super::{aside_of, beside_aside, on_ledges};
    use super::*;
    use scx_blend::{BlendAsk, BlendOptions, EndStyle, Size, blend_with};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made;

    /// A plate whose front turns, the round of its top edge before the turn stopping square there.
    fn stopped(cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let ring = [
            [0.0, 0.0],
            [30.0, 0.0],
            [59.9, 2.6],
            [59.9, 40.0],
            [0.0, 40.0],
        ];
        let at = |i: usize| ring.get(i % 5).map(|p| Point2::new(p[0], p[1])).unwrap();
        let segs = (0..5).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let doc = Document::default();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let up = made::Span::new(mm(0.0), mm(20.0));
        let plate = made::extrude(&region, &Frame::WORLD, up, &doc)
            .unwrap()
            .body;
        let picked = |m: scx_num::vector3d::Point3| {
            (m.x - 15.0).abs() + m.y.abs() + (m.z - 20.0).abs() < 1e-9
        };
        let ask = BlendAsk {
            edges: plate
                .edges()
                .filter(|e| e.middle().is_some_and(picked))
                .map(scx_brep::Edge::id)
                .collect(),
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            ends: EndStyle::Square,
            ..BlendOptions::default()
        };
        blend_with(&plate, &[ask], &opts, cx).unwrap().done.body
    }

    /// The round comes off on the balance of the offset, and is made again on it: what it took to take it off is
    /// charged once, though the second step would tell it too. That step tells all it charged, its last check with it.
    #[test]
    fn a_round_taken_off_is_paid_once() {
        let doc = Document::default();
        let (body, own) = (stopped(&mut PlainCx::new().cx(&doc)), OwnSurfaces::new());
        // the plate's front beyond the turn, on which the round's flat end stands
        let beyond = body
            .faces()
            .filter(|f| {
                f.outward_flat()
                    .is_some_and(|(_, n)| n.y < -0.5 && n.x > 1e-3)
            })
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        let [beyond] = beyond.as_slice() else {
            panic!("{beyond:?}");
        };
        for d in [0.7, -0.7] {
            let asks = [(*beyond, Length::from_mm(d))];
            let [mut first, mut second, mut whole] = [(); 3].map(|()| PlainCx::new());
            let off = aside_of(&body, &own, &asks, Offsetting::Faces, &mut first.cx(&doc));
            let off = off.unwrap().unwrap();
            let Report { work: told, .. } = *off.report();
            let cx = &mut second.cx(&doc);
            let none = &mut Vec::new();
            let made = beside_aside(&off, &body, &own, &asks, Offsetting::Faces, none, cx).unwrap();
            let Report { work: said, .. } = made.done.report;
            assert!(told > 0);
            assert_eq!(said, told + second.charged());
            on_ledges(&body, &own, &asks, none, &mut whole.cx(&doc)).unwrap();
            assert_eq!(whole.charged(), first.charged() + second.charged());
        }
    }

    /// Row `PF10409`: the round of a plate's top edge that stops square where the front turns. On one unit of
    /// work its reading is not finished, which is `Exhausted` and never "no blend of its own".
    #[test]
    fn a_round_not_read_on_a_short_budget_is_not_none() {
        let doc = Document::default();
        let mut ample = PlainCx::new();
        let cx = &mut ample.cx(&doc);
        let b = stopped(cx);
        let end = b
            .faces()
            .find_map(|f| scx_blend::square_end_at(&b, f.id(), &mut cx.budget(), cx.stop).unwrap())
            .unwrap();
        let read =
            |cx: &mut Cx<'_>| carry(&b, &OwnSurfaces::new(), &end, cx).map(|c| c.map(|c| c.face));
        assert_eq!(read(cx), Ok(Some(end.blend)));
        assert_eq!(
            read(&mut PlainCx::with_budget(1).cx(&doc)),
            Err(OffsetError::Exhausted)
        );
    }
}
