// Written for solidcorex. Apache-2.0.
//! How the two faces of a pair are handed to the general intersector, and the asks (module doc of
//! [`cross`](crate::cross)).

use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::EdgeId;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, coincident};
use scx_ssi::general::{March, Traced};
use scx_ssi::{SsiError, general};
use scx_surface::Surface;

use crate::cross::joints::Joints;
use crate::cross::meeting::Meeting;
use crate::cross::trace::banding::Banding;
use crate::cross::trace::nets::Nets;
use crate::cross::{
    Asked, BoxKey, Corner, LOOSE, asks, box_key, corner, crossing_tolerance, grown,
    names_a_net_shared, refined, shares_unbanded_joint,
};

/// A pair about to be asked: what the steps before read of it, and the surfaces it is asked as.
pub(in crate::cross) struct Asking<'s, 'n, 'b> {
    pub(in crate::cross) meeting: &'s Meeting<'b>,
    pub(in crate::cross) joints: &'s Joints,
    pub(in crate::cross) nets: &'s Nets<'n>,
    pub(in crate::cross) banding: &'s Banding,
    /// The two surfaces as asked.
    pub(in crate::cross) surfaces: [&'s Surface; 2],
    /// The same two where the intersector may keep their cells.
    pub(in crate::cross) kept_as: Option<(&'n Surface, &'n Surface)>,
    /// The surfaces the corners' balls and holes are read on.
    pub(in crate::cross) charted: [&'s Surface; 2],
    /// Whether the first ask is refused before any work.
    pub(in crate::cross) refused_at_once: bool,
}

impl<'s, 'n, 'b: 'n> Asking<'s, 'n, 'b> {
    /// How the pair `meeting` is asked.
    pub(in crate::cross) fn of(
        meeting: &'s Meeting<'b>,
        joints: &'s Joints,
        nets: &'s Nets<'n>,
        banding: &'s Banding,
    ) -> Self {
        let &Meeting {
            body,
            a,
            b,
            ia,
            ib,
            zone,
            ..
        } = meeting;
        let slow_edges = &joints.slow_edges;
        let asked_on = nets;
        let (nets, [pad_a, pad_b]) = (&asked_on.surfaces, asked_on.pads);
        // A blend face is asked as its net, whose points it is (module doc, "Blend faces"),
        // except beside a slow parting whose bands are not proved: decided from the pair's
        // shared edges and their bands before anything is asked (PF1501, PF1579).
        // perf: a pair whose unbanded slow edges are all creased at an end was refused at once;
        // now its nets are asked (row PF6383)
        let banded = |e: EdgeId| banding.holds(e);
        let unbanded = shares_unbanded_joint(body, slow_edges, banded, [ia, ib], zone);
        let (sa, sb) = match Asked::of_pair(unbanded) {
            Asked::BlendAsNet => (&*nets[0], &*nets[1]),
            Asked::AsIs => (a.surface(), b.surface()),
        };
        // The same two surfaces where both are the body's own or kept nets (`asked`, row
        // PF3955), so that the intersector keeps their cells for the faces' other pairs (row
        // PF3428).
        let own = |n: &Cow<'n, Surface>| match n {
            Cow::Borrowed(s) => Some(*s),
            Cow::Owned(_) => None,
        };
        let kept_as = match Asked::of_pair(unbanded) {
            Asked::BlendAsNet => own(&nets[0]).zip(own(&nets[1])),
            Asked::AsIs => Some((a.surface(), b.surface())),
        };
        // Each face is read at the corners as its
        // net where that net is exactly its points (a blend's, row `PF1653`), else as itself.
        let charted = [(a, &nets[0], pad_a), (b, &nets[1], pad_b)]
            .map(|(f, net, pad)| if pad == 0.0 { &**net } else { f.surface() });
        // A procedural surface asked as itself is refused at the first ask, before any work
        // (module doc, "Blend faces"): no hole would save an ask, so no ball is proved.
        let refused_at_once = [sa, sb].iter().any(|s| matches!(s, Surface::Procedural(_)));
        Self {
            meeting,
            joints,
            nets: asked_on,
            banding,
            surfaces: [sa, sb],
            kept_as,
            charted,
            refused_at_once,
        }
    }

    /// Whether both faces are collapsed to the corner `k`.
    ///
    /// A ball is proved there too (row `PF2850`, the pf87 dome's
    /// halves at their pole): the bands along the shared edges run to within a hair of
    /// the pole, and the asks between them meet there, where both faces lie within the
    /// allowance of each other all round.
    /// perf: one walk of each face's loop per shared-edge vertex, and a ball where both
    /// faces are collapsed there.
    pub(in crate::cross) fn poles(&self, k: &Corner) -> bool {
        let &Meeting { a, b, .. } = self.meeting;
        corner::collapsed_at(a, k.vertex) && corner::collapsed_at(b, k.vertex)
    }

    /// The asks left of `asked`, without those whose two boxes' images lie `reach` apart.
    ///
    /// The asks are every piece of one face's box against every piece of the other's, so a
    /// piece comes up in as many asks as the other face has pieces: each piece's image and
    /// whether it is spent (below) are worked out once and kept for the rest, the same
    /// answers (row PF4980: the parted pin's ball and ring were asked over 59272 such
    /// pairs of pieces, each enclosing both pieces' images again). Only the pairs whose
    /// images are not apart are formed, by a sweep (`asks`), in the list's order: the 73
    /// to 99% of the list `boxes_apart` dropped are never made.
    pub(in crate::cross) fn formed(
        &self,
        asked: &asks::Asks,
        reach: f64,
    ) -> Vec<(Extent2d, Extent2d)> {
        let mut images: [BTreeMap<BoxKey, Option<Extent3d>>; 2] = Default::default();
        let surfaces = self.surfaces;
        if self.refused_at_once {
            asked.first().into_iter().collect()
        } else {
            asked.pairs(reach, |k, bx| {
                let (Some(m), Some(s)) = (images.get_mut(k), surfaces.get(k)) else {
                    return None;
                };
                *m.entry(box_key(bx)).or_insert_with(|| s.box_over(bx))
            })
        }
    }

    /// What the intersector answers of one piece of each face's box. `unsettled` is set where it is left
    /// with a shared piece of surfaces proved apart in direction.
    pub(in crate::cross) fn ask(
        &self,
        terms: &Terms,
        (ea, eb): (Extent2d, Extent2d),
        cells: &mut general::KeptCells<'n>,
        unsettled: &mut bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, SsiError> {
        let &Meeting { res, allowed, .. } = self.meeting;
        let &Self {
            surfaces: [sa, sb],
            kept_as,
            ..
        } = self;
        let asked_accs = self.nets.asked_accs;
        let &Terms { reach, within, .. } = terms;
        let asked = match kept_as {
            Some((ka, kb)) => general::intersect_kept(
                ka, &ea, kb, &eb, asked_accs, res, within, cells, budget, stop,
            ),
            None => general::intersect_marched(
                sa,
                &ea,
                sb,
                &eb,
                asked_accs,
                res,
                within,
                cells.march(),
                budget,
                stop,
            ),
        };
        // A shared piece named by an ask too narrow to tell a crossing from one surface at
        // the allowance (module doc, "Narrow asks across a crossing").
        // perf: a second ask, at a finer tolerance, only where the first names a shared piece
        // of two analytic surfaces proved apart in direction; what it does not settle leaves
        // the pair open.
        // perf: likewise a proved ask without the records, only where they loosen the pair, a net
        // is asked and the first names a shared piece (module doc, "Loose records").
        let finer = match &asked {
            Ok(t) if !t.coincident.is_empty() => {
                crossing_tolerance([sa, sb], [ea, eb], allowed, reach)
            }
            _ => None,
        };
        match (asked, finer) {
            (Ok(first), Some(t)) => {
                let (answer, open) = refined(
                    first,
                    general::intersect_marched(
                        sa,
                        &ea,
                        sb,
                        &eb,
                        [Accuracy::default(); 2],
                        t,
                        Length::from_mm(within.mm().min(t.zone().mm())),
                        cells.march(),
                        budget,
                        stop,
                    ),
                );
                *unsettled |= open;
                answer
            }
            (Ok(first), None) if terms.loose && names_a_net_shared(&first, [sa, sb]) => {
                let (accs, within) = terms.own;
                match general::intersect_marched(
                    sa,
                    &ea,
                    sb,
                    &eb,
                    accs,
                    res,
                    within,
                    March::PROVED,
                    budget,
                    stop,
                ) {
                    Ok(t) if t.coincident.is_empty() => Ok(t),
                    Err(SsiError::Stopped) => Err(SsiError::Stopped),
                    _ => Ok(first),
                }
            }
            (asked, _) => asked,
        }
    }
}

/// How near the asks of a pair are read.
pub(in crate::cross) struct Terms {
    /// How far apart the images of two pieces are that are not asked.
    pub(in crate::cross) reach: f64,
    /// How near the traced curves are asked to lie.
    within: Length,
    /// Whether records loosen the pair's allowance past what its surfaces' own places need, and
    /// what the surfaces are asked at without them (module doc, "Loose records").
    loose: bool,
    own: ([Accuracy; 2], Length),
}

impl Terms {
    /// Those of the pair `meeting`, asked on `nets`.
    pub(in crate::cross) fn of(meeting: &Meeting<'_>, nets: &Nets<'_>, within: Length) -> Self {
        let &Meeting {
            res, size, allowed, ..
        } = meeting;
        let &Nets {
            pads, asked_accs, ..
        } = nets;
        // An ask whose two boxes lie apart by more than the coincidence is not asked (module
        // doc, "Asks apart"): decided from the boxes before the intersector is called, and
        // never for a procedural surface asked as itself, which is refused at its first ask,
        // before any work: only that pair is formed.
        let reach = allowed.max(coincident(res, asked_accs[0], asked_accs[1]).mm());
        let tight = coincidence_reach_3d(res, Accuracy::ZERO, Accuracy::ZERO, size).mm();
        let bare = grown([Accuracy::ZERO; 2], pads);
        let loose = allowed > LOOSE * tight && bare.is_ok();
        let own = (
            bare.unwrap_or([Accuracy::ZERO; 2]),
            Length::from_mm(within.mm().min(res.zone().mm())),
        );
        Self {
            reach,
            within,
            loose,
            own,
        }
    }
}
