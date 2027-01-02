// Written for solidcorex. Apache-2.0.
//! The bands beside the edges a pair shares, and the asks they leave (module doc of
//! [`cross`](crate::cross), "The band").

use scx_brep::{Edge, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_ssi::{SsiError, general};
use scx_surface::Surface;

use crate::cross::joints::Joints;
use crate::cross::meeting::{Ended, Kept, Meeting};
use crate::cross::trace::nets::Nets;
use crate::cross::trace::strips::Strips;
use crate::cross::{asks, band, corner};
use crate::error::CheckError;
use crate::findings::Undecided;
use crate::gaps::{Found, Lifts};

/// The proved bands of a pair, and the boxes they are taken out of.
pub(in crate::cross) struct Banding {
    /// Each banded edge's two strips.
    pub(in crate::cross) bands: Vec<(EdgeId, [band::Strip; 2])>,
    /// How far each laid edge's trims lie from it.
    pub(in crate::cross) trims: band::Trims,
    /// The box of each face that is asked.
    pub(in crate::cross) boxes: [Extent2d; 2],
    /// The periods of the two surfaces asked, along either axis.
    pub(in crate::cross) periods: [[Option<f64>; 2]; 2],
}

impl Banding {
    /// Those of the pair `meeting`, whose strips are `strips`, and what the corners read after them.
    /// The pair ends here where a face is left to its bands and a shared edge has none.
    pub(in crate::cross) fn of(
        meeting: &Meeting<'_>,
        joints: &Joints,
        nets: &Nets<'_>,
        strips: &Strips,
        within: Length,
        lifts: Lifts,
        kept: &mut Kept<'_, '_>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<(Self, corner::KeptCorners), Ended> {
        let &Meeting {
            body,
            a,
            b,
            ia,
            ib,
            ea,
            eb,
            ..
        } = meeting;
        let shared = &joints.shared;
        let band::Banded {
            corner_reads,
            bands,
            trims,
            short,
        } = proved(
            meeting, shared, nets, strips, within, lifts, kept, budget, stop,
        );
        out.asked.short |= short;
        // The bands' proofs end at a set stop with what was proved before it: no answer is made of it.
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (nets, lifted) = (&nets.surfaces, nets.lifted);
        let [ia_box, ib_box] = strips.boxes;
        // A face trimmed past its seam has pcurves outside the one turn its box is cut to: its
        // tubes are read where the box holds them (module doc, "The band").
        let domains = [nets[0].domain(), nets[1].domain()];
        let bands: Vec<_> = bands
            .into_iter()
            .map(|(e, [s, t])| {
                let strips = [
                    s.turned_into(domains[0], ia_box),
                    t.turned_into(domains[1], ib_box),
                ];
                (e, strips)
            })
            .collect();
        // Where no band holds the shared edges' ends, a net is asked all round a pole one of them
        // ends at (module doc, "Round a net's pole"; row PF4788).
        // perf: a wider ask of such a pair, whose crossings past the trim are traced too; the
        // general method refused the narrower one. The check costs 10 to 16% more on two bodies
        // measured, both undecided before. None where the pole's end was already cut off the box.
        let (ia_box, ib_box) = if bands.is_empty() {
            let at: Vec<VertexId> = shared
                .iter()
                .filter_map(|&e| body.edge(e))
                .flat_map(Edge::ends)
                .collect();
            (
                corner::round_poles(a, b, &at, ea, ia_box),
                corner::round_poles(b, a, &at, eb, ib_box),
            )
        } else {
            (ia_box, ib_box)
        };
        // A face read on its definition past its net's room (`lifted`, above) leaves the pair
        // to its bands: where a shared edge is not banded the pair is refused as before,
        // decided from the bands before anything is asked (row PF2580).
        // perf: SD297 (row PF2580): such a pair's bands are proved where it was refused at
        // once: the framed quarter-turn sheets' whole Full check goes 0.72e9 -> 5.81e9
        // instructions (twist), 0.64e9 -> 5.13e9 (end scale) and 0.94e9 -> 9.22e9 (upright,
        // proved at 128 pieces; test profile), the images enclosed apart on the definitions
        // (`band::images_apart`); a cancellation through the frame law is the lever.
        if let Some(operand) = lifted.iter().position(|&l| l)
            && shared.iter().any(|e| !bands.iter().any(|(b, _)| b == e))
        {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Err(Ended::Answered);
        }
        // A face whose box is longer than a period is asked over one period of it, and each band's
        // part past that lies in it a period over (`band` module doc, "Windows longer than a
        // period", row PF7435): taken out there too, and asked with the band.
        // perf: such a pair's asks run to their end where the first refused before.
        let periods = [&nets[0], &nets[1]].map(|n| {
            let d = n.domain();
            [d.u.period(), d.v.period()]
        });
        Ok((
            Self {
                bands,
                trims,
                boxes: [ia_box, ib_box],
                periods,
            },
            corner_reads,
        ))
    }

    /// Whether the edge `e` has its bands.
    pub(in crate::cross) fn holds(&self, e: EdgeId) -> bool {
        self.bands.iter().any(|(b, _)| *b == e)
    }

    /// What the bands leave to ask, the first face's `speeds` over its box.
    pub(in crate::cross) fn asks(
        &self,
        meeting: &Meeting<'_>,
        speeds: Option<&band::AxisSpeeds>,
    ) -> asks::Asks {
        let &Meeting {
            ea, eb, allowed, ..
        } = meeting;
        let &Self {
            ref bands,
            boxes: [ia_box, ib_box],
            periods,
            ..
        } = self;
        let laps: Vec<[Vec<Extent2d>; 2]> = bands
            .iter()
            .map(|(_, [band_a, band_b])| {
                [
                    band_a.laps(ea, ia_box, periods[0]),
                    band_b.laps(eb, ib_box, periods[1]),
                ]
            })
            .collect();
        let rest = band::beyond_all(
            bands
                .iter()
                .zip(&laps)
                .map(|((_, [s, _]), [lap, _])| (s, lap.as_slice())),
            ia_box,
        );
        // How wide a box of the first face is at least along each axis to reach the allowance
        // across (0 where its speeds are not had: no box is narrower).
        // perf: PF8080: a sweep over a band's boxes, and fewer asks where one is joined.
        let least = speeds.and_then(band::speeds_of).map_or([0.0; 2], |m| {
            m.map(|m| if m > 0.0 { allowed / m } else { 0.0 })
        });
        // The box pairs asked: the first face's rest against the second's box, then each
        // band's pieces against the second face's box less that band (`asks`).
        asks::Asks::new(
            core::iter::once((rest, vec![ib_box])).chain(bands.iter().zip(&laps).map(
                |((_, [band_a, band_b]), [lap_a, lap_b])| {
                    let mut within = band::with_slivers_joined(band_a.within(ia_box), least);
                    within.extend_from_slice(lap_a);
                    let other = core::iter::once((band_b, lap_b.as_slice()));
                    (within, band::beyond_all(other, ib_box))
                },
            )),
        )
    }
}

/// The bands beside shared edges (module doc): each edge's two bands are proved
/// apart, so the first face less all its bands is asked against the other as the
/// strips cut it, and each band of the first against the second less that edge's band.
/// Decided before anything is asked. A pair answered in closed form is asked whole
/// (module doc, "The band").
/// A face whose surface is procedural as asked either way, its net or itself, is
/// refused at the pair's first ask, whatever its bands, and so is the pair (module doc,
/// "Blend faces"); the first face's operand where both would be, and the second's only
/// where the first is asked as no procedural surface either way. Then the bands are
/// proved only where they might leave nothing to ask (`band::banded`, row PF2396).
fn proved(
    meeting: &Meeting<'_>,
    shared: &[EdgeId],
    nets: &Nets<'_>,
    strips: &Strips,
    within: Length,
    lifts: Lifts,
    kept: &mut Kept<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> band::Banded {
    let &Meeting {
        body,
        a,
        b,
        res,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let [ba, bb] = &meeting.bounds;
    let &Nets {
        surfaces: ref nets,
        pads: [pad_a, pad_b],
        own_speeds,
        ..
    } = nets;
    let &Strips {
        ref ends,
        face_speeds,
        boxes: [ia_box, _],
        ..
    } = strips;
    let Kept { uses, boxes, .. } = kept;
    let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
    let refused = procedural(&nets[0]) || (!procedural(a.surface()) && procedural(&nets[1]));
    if general::in_closed_form(a.surface(), &ea, b.surface(), &eb, res, within) {
        band::Banded {
            trims: band::Trims::of(body, shared),
            corner_reads: corner::KeptCorners::over(uses),
            ..Default::default()
        }
    } else {
        // Each face as its bands read it (`by_definition` above): its definition, no
        // pad, or its net.
        let read = [
            (a, &nets[0], pad_a, face_speeds[0], own_speeds[0]),
            (b, &nets[1], pad_b, face_speeds[1], own_speeds[1]),
        ]
        .map(|(f, net, pad, net_speeds, own)| match own {
            Some(sp) => (f.surface(), 0.0, Some(sp)),
            None => (&**net, pad, net_speeds),
        });
        band::banded(
            body,
            [a, b],
            read.map(|r| r.0),
            [ea, eb],
            [&ends[0], &ends[1]],
            [ba, bb],
            shared,
            read.map(|r| r.2),
            read.map(|r| r.1),
            own_speeds.iter().any(Option::is_some),
            allowed,
            refused.then_some(ia_box),
            boxes,
            uses,
            lifts,
            budget,
            stop,
        )
    }
}
