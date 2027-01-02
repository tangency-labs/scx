// Written for solidcorex. Apache-2.0.
//! The way each run of a cornered sweep is built and cut, decided from the geometry of all of
//! them before any is swept: its route with its leads, whether it is swept by sides, what cuts it
//! at its corners, and which of its leads are swept alone ([`Router::settled`]).
//!
//! In order: each run's cutters ([`Router::cutters`]), whether its two leads take a part of each
//! other ([`side_by_side`]), whether a lead's cutter takes a part of the run's own pieces
//! ([`Router::lead_meets`]); then, over all runs, whether what one leaves undefined sends them
//! round again.

use std::collections::BTreeMap;

use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{UnitVec3, Vec3};

use super::planned::{Planned, RunEnd};
use super::{
    AXIS_READS, Cornered, Cuts, FarEnd, Hull, LeadCut, Located, Mitre, arc_of, clear_of, clipped,
    cuts, ends, joint_bound, kept_to, one_piece, piece_bounds, prism, prisms_apart, square_meets,
    with_lead, within_piece,
};
use crate::error::{Defect, MakeError, Refusal};
use crate::frames::{Path, Piece, Rotation};
use crate::sweep::bent;
use crate::sweep::locus;
use crate::sweep::touch::Route;
use crate::sweep::walls::Profile;
use crate::sweep::walls::crossing::{self, Asks};
use crate::sweep::within::Within;

/// A run's route, frame, way and cutters, decided before any run is swept.
pub(super) struct Routed {
    pub(super) route: Path,
    pub(super) frame: Frame,
    /// Whether the run is swept by sides (module `bent`) and cut by its leads' cutters.
    pub(super) by_sides: bool,
    pub(super) boxes: Vec<(Frame, [Length; 3])>,
    pub(super) leads_past: Vec<LeadCut>,
    /// By lead, the mitre's cut of the run (PF3469), put in place of the lead's cutter once
    /// every run is routed, but at a corner where the mitre leaves the cut undefined.
    mitre_cuts: Vec<MitreCut>,
    /// The corners the run is cut at by the mitre, once every run is routed ([`cut_by_mitres`]).
    pub(super) mitred_at: Vec<usize>,
    /// The corners whose mitre kept a lead's cutter off another line's sweep (PF4040): where
    /// a neighbouring run leaves one of them unmitred, the run is routed again.
    leans_on: Vec<usize>,
    /// For a run whose leads cross in the gap past defined mitres (PF4040), whether the boxes
    /// would take a lead's wedge ([`LeadCut::wedge`]); where no run's would, those runs keep
    /// main's boxes.
    takes_wedge: Option<bool>,
}

impl Routed {
    /// The leads of the run, `p` as planned, that are swept alone (PF3954), at its entry and at its
    /// exit: the corner each goes on past and its cutter. Such a lead is no part of the run's
    /// route: the run ends square at that corner, the lead its own part, cut by its cutter alone.
    pub(super) fn alone(&self, p: &Planned) -> [Option<(Mitre, &LeadCut)>; 2] {
        let (first, last) = (self.leads_past.first(), self.leads_past.last());
        [
            p.start.cut.zip(first.filter(|c| c.alone)),
            p.end.cut.zip(last.filter(|c| c.alone)),
        ]
    }
}

/// The mitre's cut of a run at a corner, in its lead cutter's frame (PF3469).
struct MitreCut {
    /// The corner's number ([`Mitre::corner`]) and the run's side of it.
    corner: usize,
    side: locus::Side,
    /// The box's face past the mitre plane, kept to the joint's half of the run's own arc.
    cut: Vec<Point2>,
    /// The same with the lead's part beyond that half ([`with_lead`]), for what holds the lead: a
    /// run ending square at the corner is cut by `cut` alone, for it may come round to where a
    /// lead swept alone goes.
    led: Vec<Point2>,
    /// Whether the mitre leaves the cut undefined there
    /// ([`Section::mitre_misses_inner_circle`](super::Section::mitre_misses_inner_circle)).
    undefined: bool,
    /// Whether `cut` is kept to the joint's half of the run's own arc
    /// ([`Section::joint_half`](super::Section::joint_half)).
    halved: bool,
}

/// Every run planned and routed ([`Router::settled`]).
pub(super) struct Settled {
    pub(super) planned: Vec<Planned>,
    /// By run, as `planned`.
    pub(super) routed: Vec<Routed>,
    /// Where the path is cut.
    pub(super) cuts: Cuts,
    /// By piece, whether the corners at its two ends are cut besides those next to an arc:
    /// [`Taking::meet`](super::Taking::meet), and the lines whose mitres are found to meet once the
    /// runs end square ([`square_meets`]).
    pub(super) meet: Vec<bool>,
    /// The corners left to the union of their runs ([`unmitred`]).
    pub(super) unmitred: Vec<usize>,
}

impl Settled {
    /// Whether each run is cut by the mitre at every one of its cut corners.
    pub(super) fn all_mitred(&self) -> bool {
        self.planned
            .iter()
            .zip(&self.routed)
            .all(|(p, r)| p.cuts().all(|(m, _)| r.mitred_at.contains(&m.corner)))
    }
}

/// What cuts a run at its corners: a region's run has one of each list for each of its cut ends,
/// in their order; a chain's has its boxes alone.
struct Cutters<'p> {
    /// Whether the run is swept by sides ([`Routed::by_sides`]).
    by_sides: bool,
    boxes: Vec<(Frame, [Length; 3])>,
    ends: Vec<(Mitre, &'p RunEnd)>,
    leads_past: Vec<LeadCut>,
    /// The mitre's cut of the run (PF3469): the box's whole face past the mitre
    /// plane, kept short of an arc's far end as the lead's is.
    mitre_cuts: Vec<MitreCut>,
}

/// The cut of a run at one of its ends, to be asked which pieces' sweeps it takes any of
/// ([`Router::reached`]).
struct Asked<'c> {
    /// The lead's cutter there, in whose frame the cut is.
    c: &'c LeadCut,
    /// The mitre plane's normal, to the side cut away.
    past: Vec3,
    /// The piece leaving the corner, and whether the run arrives at it.
    joint: Option<usize>,
    exit: bool,
    by_sides: bool,
}

/// What a lead's cutter meets of its run's sweep ([`Router::lead_meets`]).
enum Meets {
    /// Nothing the run keeps.
    Nothing,
    /// A part of the run's sweep, by its cutter or by what the lead keeps: the lead is swept
    /// alone and cut alone.
    Alone,
    /// The same of a run swept by sides, whose leads are then all swept alone.
    Kept,
}

/// Whether the two leads of one run take a part of each other ([`side_by_side`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SideBySide {
    /// They do not, or both corners are unmitred or on a locus and each lead is swept alone for it.
    Apart,
    /// One's cutter takes a part of the sweep no other run holds.
    TakesKept,
    /// They cross in the gap past defined mitres, each swept alone: [`Routed::takes_wedge`].
    Crossing { takes_wedge: bool },
}

/// The first and last of the pieces of the run `given` that are one with its piece `from`: a piece
/// runs on through a joint inside one line or one circle's arc ([`one_piece`], a path started
/// inside a piece).
pub(super) fn own_pieces(given: &[Piece], from: usize, zone: f64) -> (usize, usize) {
    let smooth = |j: usize| match (given.get(j), given.get(j + 1)) {
        (Some(a), Some(b)) => one_piece(a, b, zone),
        _ => false,
    };
    let (mut first, mut last) = (from, from);
    while first > 0 && smooth(first - 1) {
        first -= 1;
    }
    while smooth(last) {
        last += 1;
    }
    (first, last)
}

/// Whether one of the two leads `leads_past` of a run cuts into what the other keeps, and marks
/// the leads that are swept alone for it. A run with one lead or none has nothing to ask.
///
/// A lead's cutter that takes a part of the sweep no other run holds sends a run swept
/// by sides to its leads swept alone (PF3414); any other run then keeps main's route,
/// cut by its boxes (decided here from the geometry, before any sweep): two leads of one run side
/// by side, a cutter reaching the other's kept outer corner (a section reaching across
/// more than the piece between them: sweep-review-2 F3, the D on legs with a bar wider
/// than its base), or a lead reaching across the run's own line pieces beyond the one
/// it goes on from (sweep-review-3 F1: the D on unequal legs, the short leg's lead
/// taking the long leg's foot; [`Router::lead_meets`]).
///
/// A run with a corner cut on its locus (`on_locus`) never takes the boxes, which cut on the plane:
/// where a lead's cutter would take a part of the sweep, each lead is swept alone and the run,
/// ending square there, is cut by its corners' own cuts (PF10913).
fn side_by_side(
    leads_past: &mut [LeadCut],
    mitre_cuts: &[MitreCut],
    known: &[usize],
    by_sides: bool,
    on_locus: bool,
    zone: f64,
) -> SideBySide {
    let [a, b] = leads_past else {
        return SideBySide::Apart;
    };
    let shares = |c: &LeadCut, k: &LeadCut, part: &[Point2]| {
        !prisms_apart(
            prism(&c.frame, &c.cut, c.height),
            prism(&k.frame, part, k.height),
            zone,
        )
    };
    if !(shares(a, b, &b.kept) || shares(b, a, &a.kept)) {
        return SideBySide::Apart;
    }
    if on_locus {
        for c in [a, b] {
            c.alone = true;
            c.crossing = true;
        }
        return SideBySide::Apart;
    }
    if by_sides {
        return SideBySide::TakesKept;
    }
    // where the mitre is undefined at both corners the run is cut by its leads'
    // cutters alone (PF3722), and each lead keeps its corner's outer wedge (PF3440:
    // the 300 degree sector, its arc's leads side by side in the gap; taking the
    // boxes there dropped the corners' warnings): each lead is swept alone, cut by
    // its own cutter (PF3954: past 295 degrees the leads cross in the gap, and swept
    // with the arc they made one body overlapping itself, no Boolean's operand); a
    // corner left undefined by the neighbouring run's cut (`known`) is one too
    // (PF3982: past 301 degrees the radii's leads lie side by side in the gap)
    let undefined = mitre_cuts.len() == 2
        && mitre_cuts
            .iter()
            .all(|m| m.undefined || known.contains(&m.corner));
    if undefined {
        a.alone = true;
        b.alone = true;
        return SideBySide::Apart;
    }
    // Past defined mitres the same leads, crossing in the gap, are swept alone
    // too, each cut by its mitre, and the run, ending square at both corners, by
    // both mitres (PF4040: a bar round the sector past 285 degrees; the boxes
    // took each corner's wedge from the other, short with no warning). The boxes
    // are wrong only where a lead's cutter takes the other lead's own part up to
    // its mitre (its `wedge`, unpadded); where no run's does, the runs keep
    // main's boxes, which take nothing of the body there (`takes_wedge`,
    // mitre-arc-fix-1: the padded `kept` reaches past the wedge, the sector at
    // 280 degrees, the wide bars). The outer loop alone decides, a hole's sweep
    // lying inside its own (PF4155)
    let takes_wedge = shares(a, b, &b.wedge) || shares(b, a, &a.wedge);
    for c in [a, b] {
        c.alone = true;
        c.crossing = true;
    }
    SideBySide::Crossing { takes_wedge }
}

/// Whether the convex outline `poly` holds `q`, or all but the zone of it.
fn holds(poly: &[Point2], q: Point2, zone: f64) -> bool {
    poly.len() >= 3
        && poly.iter().enumerate().all(|(k, a)| {
            let b = poly.get((k + 1) % poly.len()).copied().unwrap_or(*a);
            let side = b - *a;
            side.cross(q - *a) >= -zone * side.length()
        })
}

/// Runs whose leads cross in the gap past defined mitres (PF4040) keep main's boxes
/// unless some run's boxes would take a lead's wedge: those boxes take nothing of the
/// body, and every run then keeps the boxes ([`all_boxed`]), main's answer and cost.
fn boxed_unless_wedged(routed: &mut [Routed]) {
    if !routed.iter().any(|r| r.takes_wedge == Some(true)) {
        for r in routed.iter_mut().filter(|r| r.takes_wedge.is_some()) {
            r.leads_past.clear();
            r.mitre_cuts.clear();
            r.leans_on.clear();
            r.takes_wedge = None;
        }
    }
}

/// Of a region's runs, every one not swept by sides cut by its boxes where one of them is, so the
/// sweep is main's answer there and not part one way, part the other. A chain's runs have their
/// boxes alone already.
fn all_boxed(routed: &mut [Routed]) {
    if routed
        .iter()
        .any(|r| !r.by_sides && r.leads_past.is_empty())
    {
        for r in routed.iter_mut().filter(|r| !r.by_sides) {
            r.leads_past.clear();
            r.mitre_cuts.clear();
        }
    }
}

/// The corners whose mitre the cut of a run leaves undefined, by run: each run at such a corner
/// keeps the swept points there (PF3722), its neighbour's included. A run swept by sides
/// names none: it keeps its own lead's part there, its neighbour the mitre.
fn unmitred(routed: &[Routed]) -> Vec<usize> {
    routed
        .iter()
        .filter(|r| !r.by_sides)
        .flat_map(|r| {
            r.mitre_cuts
                .iter()
                .filter(|m| m.undefined)
                .map(|m| m.corner)
        })
        .collect()
}

/// Each run cut by its mitres (PF3469), but at a corner of `unmitred`, where the mitre leaves an
/// arc run's cut undefined: there both runs keep their leads' cutters, the swept points and
/// the corner's outer wedge (PF3722). Uses [`Routed::mitre_cuts`] up: a run's cutters are its
/// `leads_past` from here on, and [`Routed::mitred_at`] says where they are the mitre's.
fn cut_by_mitres(routed: &mut [Routed], unmitred: &[usize], located: &BTreeMap<usize, Located>) {
    for r in routed {
        let by_sides = r.by_sides;
        let cuts = core::mem::take(&mut r.mitre_cuts);
        for (c, m) in r.leads_past.iter_mut().zip(cuts) {
            // a run swept by sides is cut by the mitre too, as the pin's `cornered` cuts every
            // run by its `mitre_cutter` box (PF4369), where its cut is defined (kept to its own
            // piece and meeting no other piece's sweep of the run); elsewhere by its lead's
            // part alone, the swept points' union there, as before (the pin's box takes the
            // bend's sweep by the other corner: docs/12 `sweep-bend-at-corner-cut-short`)
            if unmitred.contains(&m.corner) || (by_sides && m.undefined) {
                continue;
            }
            // a lead swept alone by a run swept by sides (PF3414) is cut by its lead's part,
            // the run, ending square there, by the mitre, as a lead crossing past defined
            // mitres is (PF4040)
            if c.crossing || (by_sides && c.alone) {
                c.run_cut = Some(m.cut);
            } else {
                c.cut = m.led;
            }
            r.mitred_at.push(m.corner);
            if located.contains_key(&m.corner) {
                c.locus = Some((m.corner, m.side));
            }
        }
    }
}

/// Routes the runs of one sweep, reading the sweep and never what is being built.
pub(super) struct Router<'j, 'a> {
    job: &'j Cornered<'a>,
    /// Whether a piece's sweep goes past a mitre plane, asked of the section itself.
    past_mitre: Route<'a>,
    /// What a run on through the close of a closed path turns by the way round, back at the
    /// start: such a run sweeps each piece past the close with the section turned so before the
    /// piece's own station turns it.
    way_round: Option<Rotation>,
    /// The corners whose runs meet on a locus (PF10913).
    located: &'j BTreeMap<usize, Located>,
}

impl<'j, 'a> Router<'j, 'a> {
    pub(super) fn new(
        job: &'j Cornered<'a>,
        way_round: Option<Rotation>,
        located: &'j BTreeMap<usize, Located>,
    ) -> Self {
        let axes = (job.plane.origin(), job.x, job.y);
        Self {
            job,
            past_mitre: Route::of(job.path, job.closed, job.outer, axes),
            way_round,
            located,
        }
    }

    /// Every run planned and routed, of the path cut at `c`; `meet` ([`Taking::meet`]): the pieces it
    /// is cut at both ends of, to which this may add.
    ///
    /// Every run is routed up front: a run whose two leads cross in the gap past defined mitres,
    /// neither taking a part of the sweep, keeps the plain boxes, and then so does every run of the
    /// sweep but one swept by sides ([`all_boxed`]).
    ///
    /// A run whose two leads are swept alone (PF3954) ends square at both its corners; where
    /// its lines' mitres then meet inside the section (the walls' `MitresMeet` with square ends
    /// at its cut corners: the sector's two radii past 295 degrees, their mitre at the apex
    /// reaching past their far ends), those lines are cut at their corners too, as SolidCraft's
    /// `cornered` cuts every corner, and the runs are planned again (PF3982, the PF3073 route).
    /// Decided from the plan's geometry before any sweep: nothing is built twice.
    ///
    /// perf: PF3982 plans and routes the runs again (no sweep, no Boolean) only where a corner
    /// a run leaves unmitred would otherwise send a run to the boxes, or where the radii's
    /// square ends need their corners cut; at most once per corner, each pass decided from
    /// the plan's geometry. Every other sweep plans once, as before.
    ///
    /// # Errors
    ///
    /// The refusals of the plan and the routes ([`Refusal::TightArc`]), a [`Defect`].
    pub(super) fn settled(
        &self,
        mut c: Cuts,
        mut meet: Vec<bool>,
        asks: &mut Asks<'_>,
    ) -> Result<Settled, MakeError> {
        let job = self.job;
        let mut known: Vec<usize> = Vec::new();
        let (planned, mut routed) = loop {
            // (sections cut short by a stop must not send it round again)
            job.stop.check()?;
            let planned = job.planned(&c, asks)?;
            let mut routed = planned
                .iter()
                .map(|p| self.routed(p, &known, asks))
                .collect::<Result<Vec<Routed>, MakeError>>()?;
            boxed_unless_wedged(&mut routed);
            let mut found = unmitred(&routed);
            found.retain(|k| !known.contains(k));
            // routed again only where a run would otherwise take the boxes, or where a run's
            // route leans on a mitre its neighbour leaves undefined (PF4040)
            if !found.is_empty()
                && routed.iter().any(|r| {
                    !r.by_sides
                        && (r.leads_past.is_empty() || r.leans_on.iter().any(|k| found.contains(k)))
                })
            {
                known.extend(found);
                continue;
            }
            let more = match job.profile {
                Profile::Region(r) => square_meets(r, job.path, &planned, &routed, &meet, job.res)?,
                Profile::Chain(_) => Vec::new(),
            };
            if more.is_empty() {
                break (planned, routed);
            }
            meet.resize(job.pieces.len(), false);
            for i in more {
                if let Some(m) = meet.get_mut(i) {
                    *m = true;
                }
            }
            // the lines' runs do not turn a section's edge on an arc's axis in place
            // (`Cornered::on_axis`)
            if let Some(e) = job.on_axis()? {
                return Err(e);
            }
            let Some(next) = cuts(job.path, job.res, &meet, job.every) else {
                break (planned, routed);
            };
            c = next;
        };
        // in this order: a run cut by its boxes leaves no corner to a union, and which corners
        // are left to one is read before the mitres' cuts are used up
        if matches!(job.profile, Profile::Region(_)) && self.located.is_empty() {
            all_boxed(&mut routed);
        }
        let mut unmitred = unmitred(&routed);
        unmitred.sort_unstable();
        unmitred.dedup();
        cut_by_mitres(&mut routed, &unmitred, self.located);
        Ok(Settled {
            planned,
            routed,
            cuts: c,
            meet,
            unmitred,
        })
    }

    /// The run `p` routed; `known`: the corners some run is known to leave unmitred. A run
    /// refused for its cutters costs no sweep.
    fn routed(
        &self,
        p: &Planned,
        known: &[usize],
        asks: &mut Asks<'_>,
    ) -> Result<Routed, MakeError> {
        let (job, zone) = (self.job, self.job.zone);
        let (route, frame) = self.route(p)?;
        // a smooth run reaching past a bend's axis is swept apart there (module `bent`, as
        // SolidCraft's `cornered` sweeps each run by `swept_run`); its leads are lines on
        // its tangents, so the bend is smooth to them
        let by_sides = match job.profile {
            Profile::Region(r) if job.every => {
                let run = p.pieces.iter().copied();
                let leads = p.ends().map(|e| e.cut.is_some());
                bent::takes(r, &frame, &route, zone, false).map_err(|e| {
                    Within::new(job.path, &route, run)
                        .with_leads(leads)
                        .error(e)
                })?
            }
            Profile::Region(_) | Profile::Chain(_) => false,
        };
        let mut cut = self.cutters(p, by_sides, asks)?;
        let on_locus = cut
            .ends
            .iter()
            .any(|(m, _)| self.located.contains_key(&m.corner));
        let strays = cut.leads_past.iter().any(|c| c.alone);
        let two = side_by_side(
            &mut cut.leads_past,
            &cut.mitre_cuts,
            known,
            by_sides,
            on_locus,
            zone,
        );
        let mut leans_on = Vec::new();
        let mut takes_wedge = match two {
            SideBySide::Crossing { takes_wedge } => {
                // past defined mitres the route leans on them: where the neighbouring run leaves
                // one undefined, the run is routed again (PF3982's route there)
                leans_on.extend(cut.mitre_cuts.iter().map(|m| m.corner));
                Some(takes_wedge)
            }
            SideBySide::Apart | SideBySide::TakesKept => None,
        };
        let mut takes_kept = two == SideBySide::TakesKept;
        let mut alone = Vec::new();
        if !takes_kept {
            for j in 0..cut.leads_past.len() {
                match self.lead_meets(p, known, &cut, j, &mut leans_on)? {
                    Meets::Nothing => {}
                    Meets::Alone => alone.push(j),
                    Meets::Kept => {
                        takes_kept = true;
                        break;
                    }
                }
            }
        }
        // the boxes of leads that cross would take what a lead's cutter meets
        if strays || !alone.is_empty() {
            takes_wedge = takes_wedge.map(|_| true);
        }
        let Cutters {
            boxes,
            mut leads_past,
            mitre_cuts,
            ..
        } = cut;
        if takes_kept && on_locus {
            for c in &mut leads_past {
                c.alone = true;
                c.crossing = true;
            }
            takes_kept = false;
        }
        if takes_kept {
            // a run swept by sides keeps every point it sweeps (its leads' parts past the
            // mitres take none of it): each lead is swept alone and cut by its own cutter
            // alone, so no cutter reaches the other lead or the run, and the run ends
            // square at both corners (PF3414: the D on legs with a bar wider than its
            // base, the D on unequal legs)
            for c in &mut leads_past {
                c.alone = true;
            }
        } else {
            for j in alone {
                if let Some(c) = leads_past.get_mut(j) {
                    c.alone = true;
                    c.crossing = true;
                }
            }
        }
        Ok(Routed {
            route,
            frame,
            by_sides,
            boxes,
            leads_past,
            mitre_cuts,
            mitred_at: Vec::new(),
            leans_on,
            takes_wedge,
        })
    }

    /// The path the run `p` is swept along, its given pieces with its leads, and the frame its
    /// sweep starts in.
    fn route(&self, p: &Planned) -> Result<(Path, Frame), MakeError> {
        let (_, px, py) = p.start.at;
        let leads = p.ends().map(|e| e.cut.is_some());
        let route = p.route(self.job.path, leads, self.job.res)?;
        let frame = if p.piece(0) == 0 && p.start.cut.is_none() {
            *self.job.plane
        } else {
            // a tilted run's frame is its carried section's (kc-make7)
            let z = if self.job.tilted {
                px.cross(py)
            } else {
                p.start.tangent.as_vec()
            };
            let from = p.start.past().start();
            Frame::new(from, z, px).ok_or(MakeError::Defect(Defect::PlaneFrame))?
        };
        Ok((route, frame))
    }

    /// What cuts the run `p` at each corner it is cut at.
    fn cutters<'p>(
        &self,
        p: &'p Planned,
        by_sides: bool,
        asks: &mut Asks<'_>,
    ) -> Result<Cutters<'p>, MakeError> {
        let mut out = Cutters {
            by_sides,
            boxes: Vec::with_capacity(2),
            ends: Vec::with_capacity(2),
            leads_past: Vec::with_capacity(2),
            mitre_cuts: Vec::with_capacity(2),
        };
        for (m, end) in p.cuts() {
            let boxed = self.job.section(end.at).cutter(
                &m,
                end.exit,
                end.out(),
                end.lead,
                arc_of(&end.piece),
            )?;
            // a solid's run is cut by the mitre (PF3469, Brett 12-13: the mitre-trimmed
            // body, as the pin and SolidCraft build it): the box's face past the mitre
            // plane, its own piece's sweep there included. The lead's part past the
            // plane alone decides the route (what it meets of the run's other
            // pieces, `lead_meets`) and cuts a run swept by sides (module `bent`)
            if let Profile::Region(_) = self.job.profile {
                let (lead, mitre) = self.cuts_at(p, (m, end), &boxed, by_sides, asks)?;
                out.leads_past.push(lead);
                out.mitre_cuts.push(mitre);
                out.ends.push((m, end));
            }
            out.boxes.push(boxed);
        }
        Ok(out)
    }

    /// The cutter of the lead past the `end` of the run `p`, and the mitre's cut of the run there,
    /// both of the cutter box `boxed`, with whether the mitre says how far it cuts.
    fn cuts_at(
        &self,
        p: &Planned,
        (m, end): (Mitre, &RunEnd),
        boxed: &(Frame, [Length; 3]),
        by_sides: bool,
        asks: &mut Asks<'_>,
    ) -> Result<(LeadCut, MitreCut), MakeError> {
        let zone = self.job.zone;
        let (exit, dir, lead, piece) = (end.exit, end.out(), end.lead, &end.piece);
        let sec = self.job.section(end.at);
        // the section read twice for each of the lead's two cutters, and past an arc for the half of
        // it and its inner circle
        let mut reads = 4;
        if matches!(piece, Piece::Arc { .. }) {
            reads += 2 * AXIS_READS + 1;
        }
        crossing::charge(asks, reads * sec.outer.len() as u64, sec.stop)?;
        let mut c = sec.lead_cutter(&m, exit, dir, lead, boxed, false)?;
        // a corner cut on its locus takes nothing of the run's far side
        let on_locus = self.located.contains_key(&m.corner);
        // past a half turn the arc comes back round into its lead's strip: the
        // cutter kept short of the arc's far end where that is the swept set
        // (PF3571)
        let solid = matches!(self.job.profile, Profile::Region(r) if r.holes().is_empty());
        let far = if !on_locus && !by_sides && solid {
            sec.short_of_far_end(&mut c, &m, (exit, dir, lead), piece, asks)?
        } else {
            FarEnd::Whole
        };
        let mut whole = sec.lead_cutter(&m, exit, dir, lead, boxed, true)?.cut;
        if let FarEnd::Short { a, b, lift } = far {
            whole = clipped(&whole, a, b, lift);
        }
        let half = sec.joint_half(&m, exit, piece);
        if let Some((a, b, lift)) = half {
            whole = clipped(&whole, a, b, lift);
        }
        let mut undefined = sec.mitre_misses_inner_circle(&m, exit, piece);
        // (a stop as the section was read leaves its reaches short)
        sec.halted()?;
        // kept to its own piece's side of the joint where the run goes on: the
        // mitre trims its own piece's sweep only (sweep-review-1: the 60 degree
        // sector, the box's face at one end of the run of the two radii reaching
        // across into the other radius's sweep past the apex's mitre). Its own
        // piece runs on through a joint inside one line or one circle's arc (a
        // path started inside a piece): the joint is the run's next one from the
        // cut corner that is not
        let own = own_pieces(&p.given, end.own, zone);
        let own_end = if exit { own.0 } else { own.1 };
        // An arc of more than a half turn kept to the joint's half of it lies on both sides of its
        // far end's plane near the corner: that plane bounds nothing, and the next piece is asked
        let wraps = half.is_some()
            && matches!(piece, Piece::Arc { angle, .. } if angle.abs() > core::f64::consts::PI);
        let goes_on = !wraps && joint_bound(&p.given, own_end, exit).is_some();
        let cutter = c.clone();
        let asked = Asked {
            c: &cutter,
            past: end.outward(m.frame()?.0),
            joint: if exit {
                p.pieces.last().and_then(|&i| self.job.after(i))
            } else {
                p.pieces.first().copied()
            },
            exit,
            by_sides,
        };
        // the piece the run's own piece meets at its other end, in this run or past
        // the cut corner there (PF6806: a kink of 2.3e-5 rad where a line meets a
        // bend cuts the path, and hides no piece from this mitre)
        let [first, last] = piece_bounds(&p.given, own_end, p.start.cut, p.end.cut);
        let far_end = if exit { first } else { last };
        if let Some(plane) = far_end.filter(|_| !wraps) {
            match kept_to(&whole, &c, &m, exit, plane, zone)? {
                // past a cut corner the run ends on that corner's mitre already
                Some(kept) if goes_on => whole = kept,
                Some(_) => {}
                // the cutter cannot follow that plane: whole, unless it takes some
                // of what lies past it, a split piece counted whole
                None => undefined |= self.takes_beyond(p, &asked, own, &whole)?,
            }
        }
        if !undefined {
            undefined = self.takes_another(p, &asked, (&m, goes_on), own, &whole)?;
        }
        // next to an arc that comes back round close to the corner the lead reaches past the
        // joint's half: its own part there is cut too, which takes none of the run's sweep
        // ([`Router::lead_meets`]). Where the two make no one outline the leads' cutters cut
        // alone
        let mut led = whole.clone();
        // kept to the joint at its own piece's far end the cut may leave a part of the lead that
        // reaches past that plane, an arc of nearly a half turn there: the lead is then swept
        // alone and cut by its own cutter, whole
        let near = half.map_or_else(|| c.cut.clone(), |(a, b, l)| clipped(&c.cut, a, b, l));
        if !on_locus && near.iter().any(|q| !holds(&whole, *q, zone)) {
            c.alone = true;
            c.crossing = true;
        }
        if let (Some(half), false) = (half, undefined || on_locus) {
            match with_lead(&whole, &c.cut, half, zone) {
                Some(both) => led = both,
                None => undefined = true,
            }
        }
        if let Some(end) = self.job.outruns.end(m.corner, exit) {
            let axes = (c.frame.x().as_vec(), c.frame.y().as_vec());
            whole = end.outline(lead, axes.0, axes.1);
            led.clone_from(&whole);
        }
        let mitre = MitreCut {
            corner: m.corner,
            side: if exit {
                locus::Side::Before
            } else {
                locus::Side::After
            },
            cut: whole,
            led,
            undefined: undefined && !on_locus,
            halved: half.is_some(),
        };
        Ok((c, mitre))
    }

    /// Whether the cut `whole` takes any of the piece of the path past the far end of the run's
    /// own piece (the pieces `own` of the run `p`), a split piece counted whole. A helix there
    /// counts as taken.
    fn takes_beyond(
        &self,
        p: &Planned,
        asked: &Asked<'_>,
        own: (usize, usize),
        whole: &[Point2],
    ) -> Result<bool, MakeError> {
        let pieces = &self.job.pieces;
        let step = |i: usize| {
            if asked.exit {
                self.job.before(i)
            } else {
                self.job.after(i)
            }
        };
        let own_at = |k: usize| p.pieces.get(k).copied();
        let mut at = own_at(if asked.exit { own.0 } else { own.1 }).and_then(step);
        for _ in 0..pieces.len() {
            let Some(i) = at else { break };
            if (own.0..=own.1).any(|k| own_at(k) == Some(i)) {
                break;
            }
            let helix = matches!(pieces.get(i), Some((Piece::Helix { .. }, _)));
            if helix || self.reached(asked, i, whole)? {
                return Ok(true);
            }
            let on = step(i);
            let (a, b) = if asked.exit {
                (on, Some(i))
            } else {
                (Some(i), on)
            };
            let piece = |j: Option<usize>| pieces.get(j?).map(|q| q.0);
            at = match (piece(a), piece(b)) {
                (Some(a), Some(b)) if one_piece(&a, &b, self.job.zone) => on,
                _ => None,
            };
        }
        Ok(false)
    }

    /// Whether the cut `whole` at the mitre `m` meets the sweep of a piece of the run `p` other
    /// than its own (`own`) where that piece keeps it, on its own side of its two ends' planes
    /// (its neighbour's lies on the far side of the joint's plane, but for an arc of more than a
    /// half turn coming back round): where it does, the mitre does not say what it cuts of the
    /// run, and the corner keeps its leads' cutters (PF3722) (a run swept by sides too, PF4369:
    /// its neighbouring arc's sweep reaches back across the joint's plane past the arc's axis,
    /// held by its hulls). `goes_on`: whether the run goes on past its own piece, `whole` kept to
    /// that joint.
    fn takes_another(
        &self,
        p: &Planned,
        asked: &Asked<'_>,
        (m, goes_on): (&Mitre, bool),
        own: (usize, usize),
        whole: &[Point2],
    ) -> Result<bool, MakeError> {
        for (k, other) in p.given.iter().enumerate() {
            let next = k + 1 == own.0 || k == own.1 + 1;
            let beyond_half = matches!(other, Piece::Arc { angle, .. }
                if angle.abs() > core::f64::consts::PI);
            if (own.0..=own.1).contains(&k) || (next && goes_on && !beyond_half && !asked.by_sides)
            {
                continue;
            }
            // the piece's ends: a joint inside the run, or the run's cut corner;
            // what is left thinner than the zone meets nothing
            let bounds = piece_bounds(&p.given, k, p.start.cut, p.end.cut);
            // what an arc of more than a half turn sweeps lies on its side of the one end's
            // plane or of the other's, not of both
            let sides = if beyond_half {
                let (Some((a, b)), (from, to)) = (other.tangents(), ends(other)) else {
                    return Ok(true);
                };
                let [before, after] = bounds;
                [
                    [before.or(Some((from, a.as_vec()))), None],
                    [None, after.or(Some((to, -b.as_vec())))],
                ]
            } else {
                [bounds, [None, None]]
            };
            for side in sides.into_iter().take(if beyond_half { 2 } else { 1 }) {
                let part = within_piece(whole, asked.c, (m, asked.exit), side, self.job.zone)?;
                if let Some(part) = part
                    && self.reached(asked, p.piece(k), &part)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether the cut `part` takes any of the sweep of the path's piece `i`: the
    /// cutter only rules a piece out, the section against the mitre plane
    /// itself decides (PF6845: the box's padding is no part of the shape).
    fn reached(&self, asked: &Asked<'_>, i: usize, part: &[Point2]) -> Result<bool, MakeError> {
        let job = self.job;
        let Some((q, _)) = job.pieces.get(i) else {
            return Ok(false);
        };
        let c = asked.c;
        let cut = prism(&c.frame, part, c.height);
        // a line's band is square to it: across the corner's axis, or, where the line
        // runs along that axis, across the mitre plane
        let axis = c.frame.z().as_vec();
        let across = match *q {
            Piece::Line { from, to } => {
                let t = (to - from)
                    .normalized()
                    .map_or(Vec3::ZERO, UnitVec3::as_vec);
                let square = |v: Vec3| v - t * t.dot(v);
                let (u, n) = (square(axis), square(asked.past));
                let most = if u.length() >= n.length() { u } else { n };
                most.normalized().map_or(axis, UnitVec3::as_vec)
            }
            _ => axis,
        };
        // a hull that may be into the cutter at all is not ruled out: the
        // section says whether it only touches. The runs are not settled yet,
        // so each way the piece may be swept is held: as the profile's plane is
        // carried to it, and round the close of a closed path; the plane itself
        // may stand `offset` off the path
        let st = job
            .stations
            .get(i)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let near = |(x, y): (Vec3, Vec3)| {
            let sec = job.section((st.at, st.turn.apply(x), st.turn.apply(y)));
            let off = sec.lean(q) + job.offset;
            sec.hulls(q, across, asked.by_sides)
                .into_iter()
                .any(|h| !clear_of(&cut, h, off))
        };
        let turned = self.way_round.map(|w| (w.apply(job.x), w.apply(job.y)));
        let may = near((job.x, job.y)) || turned.is_some_and(near);
        Ok(may
            && asked
                .joint
                .is_none_or(|j| self.past_mitre.reaches(i, j, asked.exit)))
    }

    /// What the cutter of the lead `j` of the run `p` meets of the run's sweep, the first piece
    /// that decides it. Where only the mitres at a line's ends keep the cutter off it, their
    /// corners go to `leans_on`.
    fn lead_meets(
        &self,
        p: &Planned,
        known: &[usize],
        cut: &Cutters<'_>,
        j: usize,
        leans_on: &mut Vec<usize>,
    ) -> Result<Meets, MakeError> {
        let zone = self.job.zone;
        let by_sides = cut.by_sides;
        let (Some(c), Some(&(m, end))) = (cut.leads_past.get(j), cut.ends.get(j)) else {
            return Ok(Meets::Nothing);
        };
        // a lead swept alone is cut alone (PF3954): its cutter takes nothing of the
        // run's sweep (PF3982: the sector's radii past 295 degrees, the cutter at one
        // radius's arc corner reaching the other radius's band)
        if c.alone && !c.crossing {
            return Ok(Meets::Nothing);
        }
        let mitred = |e: &Mitre| {
            !known.contains(&e.corner)
                && !cut
                    .mitre_cuts
                    .iter()
                    .any(|u| u.undefined && u.corner == e.corner)
        };
        let whole_cut = prism(&c.frame, &c.cut, c.height);
        let wedge = prism(&c.frame, &c.wedge, c.height);
        let mut found = Meets::Nothing;
        for (k, piece) in p.given.iter().enumerate() {
            self.job.stop.check()?;
            let own = (end.parts.0..=end.parts.1).contains(&k);
            // its own arc is asked once, whole, wherever the path divides it
            if own && k != end.own {
                continue;
            }
            let (piece, from) = if own {
                (&end.piece, end.parts.0)
            } else {
                (piece, k)
            };
            // a cutter kept short of its own arc's far end takes none of its sweep
            // ([`Section::short_of_far_end`](super::Section::short_of_far_end))
            let cuts_none = own && c.short;
            if own && matches!(piece, Piece::Line { .. }) {
                continue;
            }
            // another line's sweep is what lies on its own side of its two ends'
            // planes (a joint inside the run, or a cut corner the run is mitred at):
            // the cutter's part beyond them takes none of it (PF4040: the sector's
            // radii past 295 degrees, the cutter at one radius's arc corner reaching
            // the other's band only past the apex's mitre)
            //
            // Only at a corner the run mitres: at an unmitred one the lead is swept
            // alone where its cutter reaches the line at all (PF3982). Where that
            // keeps the cutter off the line, the run leans on those mitres, and is
            // routed again where a neighbouring run leaves one unmitred
            let (part, leans) = match piece {
                Piece::Line { .. } if mitred(&m) => {
                    let (entry, exit) = (p.start.cut.filter(mitred), p.end.cut.filter(mitred));
                    let bounds = piece_bounds(&p.given, k, entry, exit);
                    let corners = [Some(m), entry, exit].map(|e| e.map(|e| e.corner));
                    let part = within_piece(&c.cut, c, (&m, end.exit), bounds, zone)?;
                    let part = part.map(|part| prism(&c.frame, &part, c.height));
                    (part, Some(corners))
                }
                _ => (Some(whole_cut.clone()), None),
            };
            let sec = self.job.placed(p.piece(from))?;
            // an arc's sweep, its own included: one turning back past the plane
            // square to it at its joint (a sector of more than a half turn) comes
            // back into its own lead's strip (sweep-seg-1: the 300 degree sector); a
            // run swept by sides is cut along its bend's axis (module `bent`)
            let hulls = if by_sides && matches!(piece, Piece::Arc { .. }) {
                Vec::new()
            } else {
                sec.hulls(piece, c.frame.z().as_vec(), false)
            };
            // sharing less than the zone (a band ending on the lead's square plane) is apart
            let meets = |cut: &Hull| {
                hulls
                    .iter()
                    .any(|h| !prisms_apart(cut.clone(), h.clone(), -zone))
            };
            // what the lead keeps, up to its mitre: where it runs into the run's own sweep the two
            // are no one body but a union's two (#4282)
            let into = !by_sides && meets(&wedge);
            if !into && (cuts_none || !part.as_ref().is_some_and(meets)) {
                if let Some(corners) = leans
                    && meets(&whole_cut)
                {
                    leans_on.extend(corners.into_iter().flatten());
                }
                continue;
            }
            if by_sides {
                return Ok(Meets::Kept);
            }
            // The cutter is the lead's: it may take nothing another piece sweeps. So the lead is
            // swept alone and cut by it alone, and the run, ending square there, is cut by the
            // mitre, kept to its own piece, or by nothing at a corner left unmitred (PF3954).
            // Only past an arc of more than a half turn that turns out of the corner's plane is
            // the mitre's cut not kept to the arc's near half: it would take the far end
            let unkept = |u: &MitreCut| !(u.halved || u.undefined || known.contains(&u.corner));
            if let Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } = *piece
                && own
                && angle.abs() > core::f64::consts::PI
                && cut.mitre_cuts.get(j).is_some_and(unkept)
            {
                let off = start - centre;
                let out = off - axis.as_vec() * off.dot(axis.as_vec());
                let radius = out.length();
                return Err(MakeError::Refused(Refusal::TightArc {
                    piece: p.piece(k),
                    radius,
                    reach: sec.reach(start, -out / radius),
                }));
            }
            found = Meets::Alone;
        }
        Ok(found)
    }
}
