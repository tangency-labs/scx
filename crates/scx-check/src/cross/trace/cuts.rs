// Written for solidcorex. Apache-2.0.
//! What is taken out of a pair's asks before the first: about the corners the faces share, inside an
//! edge where they turn tangent, and past a joint's end (module doc of [`cross`](crate::cross),
//! "Corners decided first").

use scx_brep::EdgeId;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::cross::corner::Local;
use crate::cross::joints::Joints;
use crate::cross::meeting::{Ended, Meeting};
use crate::cross::trace::asking::Asking;
use crate::cross::trace::banding::Banding;
use crate::cross::{
    Corner, CornerCut, Halt, asks, band, corner, cusp, dropped_at, opposite, parted,
    past_joint_ends, pole_runs, toward_run,
};
use crate::findings::VanishingTouch;
use crate::gaps::Found;

/// The balls and boxes proved to hold no crossing.
pub(in crate::cross) struct Cuts<'b> {
    /// The balls proved, each by its centre and radius: an ask with a box inside one is
    /// not asked (module doc, "Corners decided first").
    pub(in crate::cross) balls: Vec<(Point3, f64)>,
    /// What the corners take out of the asks, taken out once every corner is read: the holes
    /// of two corners on one side of a face are brought to one width first where they differ
    /// by a rounding (`corner::levelled`).
    taken: Vec<CornerCut>,
    /// The end of the one shared edge at a net's pole, where no ball is proved and the asks are left
    /// to the trimmed faces.
    pub(in crate::cross) tip: Option<parted::Joint<'b>>,
    /// The balls proved about places inside a shared edge ([`band::graze`]).
    pub(in crate::cross) grazes: Vec<Local>,
    /// How far the bands' dropped tube end runs reach from each of the shared corners.
    pub(in crate::cross) runs: Vec<f64>,
}

/// A corner the two faces share, as its ball and holes are sized.
struct Place<'k> {
    corner: &'k Corner,
    /// How far the dropped runs reach from it.
    least: f64,
    /// The dropped runs there, each face's.
    towards: [Vec<Extent2d>; 2],
}

impl<'b> Cuts<'b> {
    /// The corner holes (module doc, "Corners decided first"): at a vertex the faces
    /// share (with no edge, or where a shared edge's tube drops an end run), a ball the
    /// geometry proves holds no common point past its inner disc takes a uv box of each
    /// face about the vertex out of every ask.
    /// Where a shared edge's tube drops an end run at the vertex, the ball reaches at least
    /// past the run (`band` module doc, "Tubes").
    pub(in crate::cross) fn of(
        asking: &Asking<'_, '_, 'b>,
        corner_reads: &mut corner::KeptCorners,
        kept_speeds: &mut band::KeptSpeeds,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let (meeting, bands) = (asking.meeting, &asking.banding.bands);
        let (body, refused_at_once) = (meeting.body, asking.refused_at_once);
        let runs: Vec<f64> = meeting
            .corners()
            .iter()
            .map(|k| dropped_at(body, bands, k.vertex))
            .collect();
        let mut cuts = Self {
            balls: Vec::new(),
            taken: Vec::new(),
            tip: None,
            grazes: Vec::new(),
            runs: Vec::new(),
        };
        for (k, &least) in meeting
            .corners()
            .iter()
            .zip(&runs)
            .filter(|_| !refused_at_once)
        {
            if left_to_the_asks(asking, k, least) {
                continue;
            }
            let place = Place {
                corner: k,
                least,
                towards: dropped_runs(asking, k),
            };
            cuts.at_poles(asking, &place, budget, stop, out)?;
            let ball = cuts.ball(asking, &place, corner_reads, budget, stop, out)?;
            if let Some(ball) = ball {
                cuts.balls.push(ball);
                cuts.holes(
                    asking,
                    &place,
                    ball,
                    corner_reads,
                    kept_speeds,
                    budget,
                    stop,
                    out,
                )?;
            }
        }
        cuts.inside_edges(asking, kept_speeds, budget, stop, out)?;
        cuts.runs = runs;
        Ok(cuts)
    }

    /// The product of the two faces' regions at a corner both are collapsed to, where it is proved.
    fn at_poles(
        &mut self,
        asking: &Asking<'_, '_, 'b>,
        place: &Place<'_>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<(), Ended> {
        let &Meeting {
            body,
            a,
            b,
            accs_mm,
            allowed,
            ea,
            eb,
            ..
        } = asking.meeting;
        let (meeting, shared) = (asking.meeting, &asking.joints.shared);
        let &Place {
            corner: k,
            ref towards,
            ..
        } = place;
        // Two pole charts cusped at the vertex (row `PF5556`, [`cusp`] module doc): each
        // core decided alone is taken out of its face's asks, and the products proved to
        // meet only along the joint (the cores', the transition's out past the tubes'
        // dropped runs there) out of those products only.
        // The budget's exhaustion or the check's stop there ends the pair as anywhere else.
        if asking.poles(k) {
            match cusp::taken(
                [(a, ea, &towards[0]), (b, eb, &towards[1])],
                k,
                shared,
                accs_mm,
                allowed,
                budget,
                stop,
            ) {
                Ok(Some(taken)) => self.taken.push(CornerCut::Cusp(taken)),
                Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                Err(cusp::Open::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(cusp::Open::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        // Two faces collapsed to the vertex on opposite sides of it (row `PF7206`,
        // [`opposite`] module doc): the product of their regions there, proved to meet
        // only at the vertex, is taken out. A shared edge into the vertex leaves it on one
        // side of any plane, so there is nothing to try with one.
        let joined = |e: &EdgeId| body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex));
        if asking.poles(k) && !shared.iter().any(joined) {
            let faces = [(a, ea), (b, eb)];
            match opposite::taken(faces, k.vertex, k.at, accs_mm, allowed, budget, stop) {
                Ok(Some(regions)) => self.taken.push(CornerCut::Product(regions)),
                Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                Err(cusp::Open::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(cusp::Open::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        Ok(())
    }

    /// The ball about a corner past whose inner disc the faces are proved to hold no common point;
    /// `None` where none is proved.
    fn ball(
        &mut self,
        asking: &Asking<'_, '_, 'b>,
        place: &Place<'_>,
        corner_reads: &mut corner::KeptCorners,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Option<(Point3, f64)>, Ended> {
        let &Meeting {
            body,
            a,
            b,
            allowed,
            ea,
            eb,
            ..
        } = asking.meeting;
        let meeting = asking.meeting;
        let [ba, bb] = &meeting.bounds;
        let (shared, charted, pads) = (&asking.joints.shared, asking.charted, asking.nets.pads);
        let banded_trims = &asking.banding.trims;
        let &Place {
            corner: k,
            least,
            ref towards,
        } = place;
        // The ball's reach is chosen once, from the geometry, before anything is asked:
        // at least the dropped runs' reach, and far enough that the certified image of
        // each face's uv hull of the foot and its dropped runs lies in it, so the hole
        // can take the whole run (row `PF2307`, `corner::reach_toward`). One ball, no
        // second try at another radius.
        // perf: one hull image enclosure per face here, and the ball's charts and holes of
        // the wider reach; touching_flat round and check fell (r14 124.8e9 -> 53.8e9
        // instructions, r16 214.5e9 -> 39.5e9), r3 unchanged (row PF2307).
        let near = corner::least_ball(allowed).max(least);
        let mut walk = corner::Walk::over(&corner_reads.uses, body, budget, stop);
        let reach = [(a, ea, 0), (b, eb, 1)]
            .iter()
            .filter_map(|&(f, uv, j)| {
                let at = body.vertex(k.vertex)?.point();
                corner::reach_toward(
                    &mut walk,
                    f,
                    charted.get(j)?,
                    uv,
                    (k.vertex, near),
                    at,
                    towards.get(j)?,
                )
            })
            .fold(least, f64::max);
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        let Local::Ball { at, r, .. } = corner::local(
            corner_reads,
            body,
            [a, b],
            charted,
            [ba, bb],
            k.vertex,
            k.gap,
            allowed,
            0.0,
            reach,
            banded_trims,
            budget,
            stop,
        ) else {
            // A tube ending at a net's pole can leave a run the corner
            // cannot read as a graph. Decide the remaining boxes directly
            // on the two trimmed faces where possible (parted::Joint).
            if least > 0.0
                && pads == [0.0; 2]
                && let [id] = shared.as_slice()
                && let Some(edge) = body.edge(*id)
                && edge.ends().contains(&k.vertex)
                && [a, b].iter().any(|&f| {
                    matches!(f.surface(), Surface::Nurbs(_)) && corner::collapsed_at(f, k.vertex)
                })
            {
                self.tip = parted::Joint::new(edge, k.vertex);
            }
            return Ok(None);
        };
        Ok(Some((at, r)))
    }

    /// Each face's holes about a corner, from its ball (`at`, `r`).
    fn holes(
        &mut self,
        asking: &Asking<'_, '_, 'b>,
        place: &Place<'_>,
        (at, r): (Point3, f64),
        corner_reads: &mut corner::KeptCorners,
        kept_speeds: &mut band::KeptSpeeds,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<(), Ended> {
        let &Meeting {
            body, a, b, ea, eb, ..
        } = asking.meeting;
        let (meeting, charted) = (asking.meeting, asking.charted);
        let &Banding {
            boxes: [ia_box, ib_box],
            periods,
            ..
        } = asking.banding;
        let &Place {
            corner: k,
            ref towards,
            ..
        } = place;
        // Each face's hole on its own: a common point with either face's parameters in
        // its hole lies in the ball, so one face's hole is taken out where the other's is
        // not found (row `PF2715`: a short edge of the other face's at the vertex lies in
        // the ball whole, and its passage is not read).
        let mut walk = corner::Walk::over(&corner_reads.uses, body, budget, stop);
        let found = [
            corner::hole(
                corner_reads,
                &mut walk,
                a,
                charted[0],
                ea,
                k.vertex,
                at,
                r,
                &towards[0],
                kept_speeds,
            ),
            corner::hole(
                corner_reads,
                &mut walk,
                b,
                charted[1],
                eb,
                k.vertex,
                at,
                r,
                &towards[1],
                kept_speeds,
            ),
        ];
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        if found.iter().all(Option::is_none) {
            return Ok(());
        }
        // perf: where one hole is found and the other not, the found one is grown and cut
        // out where before the asks were left whole: `corner::spent`'s cells for that face,
        // and its asks cut in up to four.
        // Each hole grown, as one box, over the cells beside it whose image lies in the
        // ball (row `PF2331`, `corner::spent`, `corner::grown`), and, where a tube dropped
        // a run at the vertex, the run's own hull beside it (`corner::run_hole`, row
        // PF2458): the square about the foot stops where its far corner across the run
        // leaves the ball, short of the kept tube. A face with the square alone is cut by
        // it as before ([`corner::less`]); a face with none is not cut.
        let [ha, hb] = found;
        let holes = [(a, 0, ea, ha), (b, 1, eb, hb)].map(|(f, j, uv, h)| {
            let Some(h) = h else {
                return Vec::new();
            };
            let h = charted.get(j).map_or(h, |s| {
                let sx = corner::seam_box(&mut walk, f, s, (k.vertex, r), uv);
                corner::grown(h, &corner::spent(f, s, sx, k.vertex, at, r, h), sx)
            });
            let run = towards.get(j).and_then(|t| {
                corner::run_hole(&mut walk, f, charted.get(j)?, uv, k.vertex, at, r, t)
            });
            let mut hs = vec![h];
            // perf: a seam's copies of the hole, only where a face's seam runs into the
            // vertex (row PF2850).
            if let Some(s) = charted.get(j) {
                hs.extend(corner::seam_copies(&mut walk, f, s, (k.vertex, r), h));
                // Only where both faces are collapsed to the vertex (row `PF2850`): beside
                // a face that is not (11429 call 6's revolved face on its axis against a
                // plane), the strip changed the asks and two pairs were refused.
                if asking.poles(k) {
                    hs.extend(corner::pole_holes(
                        &mut walk,
                        f,
                        s,
                        uv,
                        k.vertex,
                        at,
                        r,
                        kept_speeds,
                    ));
                }
            }
            hs.extend(run);
            // Each hole a period over too, where the face is asked over one period of a longer
            // box (row PF7435), as its bands are.
            if let (Some(&asked), Some(&turns)) = ([ia_box, ib_box].get(j), periods.get(j)) {
                hs.extend(band::laps(&hs, uv, asked, turns));
            }
            hs
        });
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        self.taken.push(CornerCut::Holes(holes));
        Ok(())
    }

    /// The places inside a shared edge its bands do not decide where the faces turn tangent
    /// (module `band::graze`, row PF12572): a ball proved there is taken out as a corner's is.
    /// perf: PF12572: one walk of each face's loops where there is such an edge, 64 readings of
    /// the two normals along each, and a proof a place found, in place of the intersector's stall there.
    fn inside_edges(
        &mut self,
        asking: &Asking<'_, '_, 'b>,
        kept_speeds: &mut band::KeptSpeeds,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<(), Ended> {
        let &Meeting {
            body,
            a,
            b,
            allowed,
            ea,
            eb,
            ..
        } = asking.meeting;
        let (meeting, shared) = (asking.meeting, &asking.joints.shared);
        let &Banding {
            boxes: [ia_box, ib_box],
            periods,
            ..
        } = asking.banding;
        let (charted, pads) = (asking.charted, asking.nets.pads);
        let refused_at_once = asking.refused_at_once;
        if !refused_at_once && pads == [0.0; 2] {
            let [on_a, on_b] = charted;
            let [per_a, per_b] = periods;
            let one = (a, ea, on_a, ia_box, per_a);
            let two = (b, eb, on_b, ib_box, per_b);
            let open_edges: Vec<_> = (shared.iter().filter(|&&e| !asking.banding.holds(e)))
                .filter_map(|&e| body.edge(e))
                .collect();
            let read = band::graze::balls(
                &open_edges,
                [one, two].map(|(face, uv, surface, _, _)| band::graze::Side { face, surface, uv }),
                allowed,
                budget,
                stop,
            );
            let read = match read {
                Ok(read) => read,
                Err(h) => return meeting.halt(h, out),
            };
            for ball in read {
                self.balls.push((ball.at, ball.r));
                self.grazes.push(Local::Ball {
                    at: ball.at,
                    r: ball.r,
                    inner: allowed,
                });
                let [p, q] = ball.feet;
                let holes = [(one, p), (two, q)].map(|((f, uv, on, asked, turns), foot)| {
                    let hole = corner::hole_at(f, on, uv, foot, ball.at, ball.r, &[], kept_speeds);
                    let mut hs = Vec::from_iter(hole);
                    hs.extend(band::laps(&hs, uv, asked, turns));
                    hs
                });
                self.taken.push(CornerCut::Holes(holes));
            }
        }
        Ok(())
    }

    /// Takes them out of the asks of the faces' `boxes`.
    pub(in crate::cross) fn out_of(&mut self, boxes: [Extent2d; 2], asked: &mut asks::Asks) {
        for (j, &bx) in boxes.iter().enumerate() {
            corner::levelled(
                bx,
                self.taken
                    .iter_mut()
                    .filter_map(|c| match c {
                        CornerCut::Holes(holes) => holes.get_mut(j),
                        CornerCut::Cusp(_) | CornerCut::Product(_) => None,
                    })
                    .flatten(),
            );
        }
        for cut in &self.taken {
            cut.out_of(asked);
        }
    }
}

/// Whether nothing is taken out at the corner `k`, which the dropped runs reach `least` from.
///
/// With a shared edge, only a vertex a tube drops an end run at is left to the asks
/// near the joint; elsewhere the bands decide it and the ball would save no ask.
/// perf: a ball proved at every shared-edge vertex cost the blend room checks of
/// rig 021 +8% (65.2e9 -> 70.6e9 instructions) with no verdict moved. At the
/// dropped runs' vertices only (row PF1653, SD row asked): rig 021 +3.9% (67.7e9),
/// every-block cylinder crease r1 +1.7%, 1207 r0-5 round and check 60.2e9 ->
/// 67.6e9 (its two refused pairs now asked and decided).
fn left_to_the_asks(asking: &Asking<'_, '_, '_>, k: &Corner, least: f64) -> bool {
    let &Meeting { body, a, b, .. } = asking.meeting;
    let &Banding {
        ref bands,
        boxes: [ia_box, ib_box],
        ..
    } = asking.banding;
    let Joints {
        shared, creases, ..
    } = asking.joints;
    // So too where a shared edge's side band is cut short of either face's box at
    // the vertex (row PF2392; module doc, "Corners decided first"): the strip past the
    // cut is asked with the rest of the box up to the vertex, where the faces touch
    // along the joint's line run on past the edge.
    // perf: a ball proved at such vertices only, found by one `corner::foot` a face
    // and its bands read at a shared-edge vertex with no dropped run; a private loft
    // body's full check 4,391,286 units with one pair left Exhausted -> 1,434,504, all
    // decided (row PF2392, docs/research/88 "sc-hangs-4 slice 2").
    let short = || {
        [(a, ia_box), (b, ib_box)]
            .iter()
            .enumerate()
            .any(|(j, &(f, bx))| {
                // Every foot: a face whose seam runs into the vertex has one at each
                // end of its box across it (row PF2850).
                corner::feet(f, k.vertex).into_iter().any(|at| {
                    bands.iter().any(|(e, strips)| {
                        body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex))
                            && strips.get(j).is_some_and(|s| s.cut_short_at(at, bx))
                    })
                })
            })
    };
    // And at an end of a crease the bands do not decide (module doc, "Corners decided
    // first", a crease's unbanded end; rows PF3031, PF3032): the pair is asked whole
    // there, and where the crease closes to one tangent plane at its end the faces lie
    // within the allowance of each other beside the vertex. Only a crease: at a smooth
    // joint's end the holes leave a sliver along the joint the asks do not resolve.
    let unbanded_crease = || {
        creases.iter().any(|&e| {
            !asking.banding.holds(e) && body.edge(e).is_some_and(|e| e.ends().contains(&k.vertex))
        })
    };
    !shared.is_empty() && least == 0.0 && !short() && !asking.poles(k) && !unbanded_crease()
}

/// The runs the bands' tubes dropped at the corner `k`, each face's.
/// Where both faces are collapsed to the vertex, a side band's dropped run there
/// too (row `PF2850`, [`pole_runs`]).
fn dropped_runs(asking: &Asking<'_, '_, '_>, k: &Corner) -> [Vec<Extent2d>; 2] {
    let &Meeting { body, a, b, .. } = asking.meeting;
    let &Banding {
        ref bands,
        boxes: [ia_box, ib_box],
        ..
    } = asking.banding;
    [(a, ia_box, 0), (b, ib_box, 1)].map(|(f, bx, j)| {
        let mut runs = toward_run(body, bands, k.vertex, j);
        if asking.poles(k) {
            runs.extend(pole_runs(body, bands, f, bx, k.vertex, j));
        }
        runs
    })
}

/// Past a slow joint's end (module doc, "Past a joint's end", row PF3438): each face's
/// side band's strip past its stretch toward each end of the edge, where proved outside
/// that face, is taken out of every ask. Decided from the bands and the faces' trims
/// before anything is asked.
/// perf: up to (`PAST_HALVINGS` + 1) widths of up to 2 * `PAST_HALVINGS` + 2 cell side
/// tests each along each side band's strip past its stretch, on slow joints only, and
/// the asks cut by the nested boxes taken.
pub(in crate::cross) fn past_ends(asking: &Asking<'_, '_, '_>, asked: &mut asks::Asks) {
    let &Meeting { body, a, b, .. } = asking.meeting;
    let &Banding {
        ref bands,
        boxes: [ia_box, ib_box],
        ..
    } = asking.banding;
    let slow_edges = &asking.joints.slow_edges;
    let outside = [(a, ia_box, 0), (b, ib_box, 1)]
        .map(|(f, bx, k)| past_joint_ends(body, bands, slow_edges, f, bx, k));
    if outside.iter().any(|o| !o.is_empty()) {
        let [out_a, out_b] = &outside;
        // Each band's boxes cut the rest across the band's side (`corner::less_along`).
        let less = |bx: Extent2d, out: &[(usize, Vec<Extent2d>)]| {
            out.iter().fold(vec![bx], |parts, (axis, boxes)| {
                parts
                    .into_iter()
                    .flat_map(|p| corner::less_along(p, boxes, *axis))
                    .collect()
            })
        };
        let (cut_a, cut_b) = (|x| less(x, out_a), |y| less(y, out_b));
        asked.cut([&cut_a, &cut_b]);
    }
}

/// A face vanishing at a vertex the pair shares, beside one of its supports (module
/// doc of `corner`, "A face vanishing at the vertex", row PF5286): its run from the
/// vertex proved within the allowance of its supports on its own net
/// (`corner::vanishing_run`) is the faces' touch there, recorded, and taken out of
/// every ask on that face, so the intersector does not meet the faces lying one within
/// the allowance there.
/// perf: a few control-point hulls of the net per piece of the run, only for a pair
/// with a face vanishing at a shared vertex.
pub(in crate::cross) fn vanishing(
    asking: &Asking<'_, '_, '_>,
    asked: &mut asks::Asks,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) {
    let &Meeting {
        body,
        a,
        b,
        ia,
        ib,
        allowed,
        ..
    } = asking.meeting;
    let [sa, sb] = asking.surfaces;
    let refused_at_once = asking.refused_at_once;
    if !refused_at_once {
        for (k, (f, g, s)) in [(a, b, sa), (b, a, sb)].into_iter().enumerate() {
            for (vertex, hole) in corner::vanishing_run(body, f, g, s, allowed, budget, stop) {
                let touch = VanishingTouch {
                    a: ia,
                    b: ib,
                    vertex,
                };
                // recorded only where the run takes something out of an ask
                if !asked.any_on(k, |cut| corner::less(cut, hole) != [cut]) {
                    continue;
                }
                if !out.touches.contains(&touch) {
                    out.touches.push(touch);
                }
                let whole = |bx: Extent2d| vec![bx];
                let less = |bx: Extent2d| corner::less(bx, hole);
                let cut: [&dyn Fn(Extent2d) -> Vec<Extent2d>; 2] = if k == 0 {
                    [&less, &whole]
                } else {
                    [&whole, &less]
                };
                asked.cut(cut);
            }
        }
    }
}
