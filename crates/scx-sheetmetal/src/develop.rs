// Written for solidcorex. Apache-2.0.
//! Laying a sheet out flat (research 78 §4.1 and §4.6, rows SH3 and SH4): each panel on its
//! neutral surface, the pieces that bends and seams hold together laid out from their anchors,
//! each bend's zone with its ends and reliefs and what its panels give up to it, the joints that
//! close a loop, the rips that part panels and the reliefs cut at corners.
//!
//! | pin (`develop/layout.rs`, `flat.rs`) | here |
//! |---|---|
//! | `develop(sheet, anchors) -> Result<Development, Refusal>` | [`develop`] takes the charts' [`Aim`] and returns [`SheetError`] |
//! | `most_material` in each pick, its areas worked out again each time, `O(P²)` | each area once, the panels ranked once, `O(P log P)` |
//! | `lay_out(.., &mut placements, &mut followed)` | a walk that owns them and returns each piece |
//! | `add_zone(out: &mut Development, ..)` | returns its zone and trims |
//! | `placements: Vec<Option<Rigid2>>` | every panel is placed: [`Development::placement`] |
//! | a duplicate anchor read from its first entry | [`Refusal::AnchoredTwice`] |
//! | a closing joint with no frame skipped | [`JointRefusal::NoDirection`] |
//! | a rip's new edge: a spline through its points; a crossing search out of steps: its midpoint | the closed form where one holds, else recorded [`FitBound::Unproven`] ([`Development::fits`]); a search past [`CROSSING_WORK`]: [`JointRefusal::CrossingsUnresolved`] |
//! | torn and outline ends: splines checked at samples | cubic pieces with a proved bound, or the bound reached at the piece limit ([`Development::fits`]) |
//! | a slot or an obround no wider than 0: recorded unrelieved | [`JointRefusal::ReliefWidth`] |
//! | a corner relief whose zones are missing or run alike: skipped | [`Refusal::Corner`] |
//! | a curve in a kept tail's band: its box read | its crossings with the band's lines and its points square to the bend |

use core::f64::consts::TAU;

use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::bend::JointFrame;
use crate::chart::{Aim, Flat};
use crate::cross::{Unresolved, crossings, line_past, square_to};
use crate::joint::{Anchor, Bend, Joint, JointKind, Relief, Tail};
use crate::outline::Outline;
use crate::refusal::{JointRefusal, Refusal, SheetDefect, SheetError};
use crate::relief::{corner_cut, obround, outline_end, panel_across, polygon, side_reach, torn};
use crate::rigid::Rigid2;
use crate::rip::{RipSide, cut_by_rips, rip_bands};
use crate::seg::{SegMeasure, arc_angles};
use crate::sheet::{JointId, PanelId, Sheet};
use scx_planar::Segment;

/// How far a trim's band runs past its panel's anchor at the least, so that an edge lying on
/// the anchor leaves no sliver (mm).
pub const REACH_TOL: f64 = 1e-3;

/// How far past a band's lines a panel's outline still counts as in the band (mm).
pub const EDGE_TOL: f64 = 1e-6;

/// Below this width (mm) a zone's ends are read as square across it: no slant to carry on.
const ZONE_WIDTH_TOL: f64 = 1e-12;

/// The least gap between pieces laid side by side (mm); ten thicknesses where that is more.
pub const PIECE_GAP: f64 = 5.0;

/// How much work one development's searches for where curves cross may take: each pair of
/// pieces tested and each split charges one. A work limit, never a truncation: past it the
/// joint is refused ([`JointRefusal::CrossingsUnresolved`]).
pub const CROSSING_WORK: u64 = 1 << 24;

/// A sheet laid out flat.
#[derive(Debug, Clone, PartialEq)]
pub struct Development {
    placements: Vec<Rigid2>,
    panels: Vec<Option<FlatPanel>>,
    pieces: Vec<Vec<PanelId>>,
    anchored: usize,
    zones: Vec<Zone>,
    trims: Vec<Trim>,
    loops: Vec<Mismatch>,
    cuts: Vec<Outline>,
    fits: Vec<Fit>,
    deviation: f64,
}

impl Development {
    /// Where panel `id`'s neutral chart lies in the flat frame (a planar panel's neutral chart is
    /// its chart). Every panel of the sheet has one.
    #[must_use]
    pub fn placement(&self, id: PanelId) -> Option<Rigid2> {
        self.placements.get(id.index()).copied()
    }

    /// Every panel's placement, in the order of [`Sheet::panel_ids`].
    #[must_use]
    pub fn placements(&self) -> &[Rigid2] {
        &self.placements
    }

    /// Panel `id` in the flat frame. `None` for a panel with no material.
    #[must_use]
    pub fn panel(&self, id: PanelId) -> Option<&FlatPanel> {
        self.panels.get(id.index()).and_then(Option::as_ref)
    }

    /// The pieces of the flat pattern: the panels that bends and seams hold together, each from
    /// the panel it is laid out from. The anchored pieces come first ([`Development::anchored`])
    /// and lie where their anchors put them; the others are laid beside them, left to right.
    #[must_use]
    pub fn pieces(&self) -> &[Vec<PanelId>] {
        &self.pieces
    }

    /// How many of the first [`Development::pieces`] an anchor holds where it put them: with no
    /// anchors at all, the first piece keeps the flat frame and counts as held.
    #[must_use]
    pub const fn anchored(&self) -> usize {
        self.anchored
    }

    /// Each bend's zone in the flat frame, in the order of its joints.
    #[must_use]
    pub fn zones(&self) -> &[Zone] {
        &self.zones
    }

    /// What to take out of each panel before the pieces are joined: its material between its
    /// tangent line and a bend's anchor, along the zone and, where its tail is trimmed, beyond it.
    #[must_use]
    pub fn trims(&self) -> &[Trim] {
        &self.trims
    }

    /// The bends and seams that close a loop, where the layout reached both panels another way.
    #[must_use]
    pub fn loops(&self) -> &[Mismatch] {
        &self.loops
    }

    /// What is cut from the flat, from every piece it reaches: the sheet's cuts.
    #[must_use]
    pub fn cuts(&self) -> &[Outline] {
        &self.cuts
    }

    /// Each edge the layout follows rather than builds exactly, with how near it is proved to
    /// what it stands for: a rip's new edge that is no closed form, and a zone's end torn or
    /// following its panels' outlines.
    #[must_use]
    pub fn fits(&self) -> &[Fit] {
        &self.fits
    }

    /// The furthest any panel's flat outline lies from its neutral surface's image: 0 where
    /// every chart is exact (planes and rolls), the cones' proved bound otherwise.
    #[must_use]
    pub const fn deviation(&self) -> f64 {
        self.deviation
    }
}

/// A panel laid flat. For each loop of its outline, `from` gives what each segment is in the
/// sheet.
#[derive(Debug, Clone, PartialEq)]
pub struct FlatPanel {
    /// Its material, in the flat frame.
    pub outline: Outline,
    /// What each segment of each of its loops is in the sheet, loop by loop as
    /// [`Outline::loops`].
    pub from: Vec<Vec<EdgeFrom>>,
}

/// What an edge of a flat panel is in its sheet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EdgeFrom {
    /// Segment `k` of the same loop of the panel's own region, or a piece of it.
    Own(usize),
    /// The new edge a rip, by its joint, cuts the panel back to, or a piece of it.
    Rip(JointId),
}

/// An edge the layout follows rather than builds exactly: the joint it is for, which edge, and
/// how near it is to what it stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fit {
    /// The rip or the bend.
    pub joint: JointId,
    /// Which edge.
    pub what: Fitted,
    /// How near.
    pub bound: FitBound,
}

/// Which edge a [`Fit`] is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fitted {
    /// A rip's new edge on this panel.
    Rip(PanelId),
    /// A bend zone's end: 0 at the anchors' origin, 1 at the other.
    ZoneEnd(usize),
}

/// How near a followed edge is to what it stands for (mm).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FitBound {
    /// No point of it is further than this, proved.
    Proven(f64),
    /// Not proved: the bound reached where the pieces ran out ([`hermite::MAX_PIECES`]
    /// (`crate::hermite::MAX_PIECES`)), or `None` where no bound is worked out (a rip's spline
    /// through its points).
    Unproven(Option<f64>),
}

impl FitBound {
    /// The weaker of two bounds on one edge's parts: unproven if either is, and the larger.
    #[must_use]
    pub fn worse(self, other: Self) -> Self {
        match (self, other) {
            (Self::Proven(a), Self::Proven(b)) => Self::Proven(a.max(b)),
            (Self::Unproven(None), _) | (_, Self::Unproven(None)) => Self::Unproven(None),
            (
                Self::Unproven(Some(a)) | Self::Proven(a),
                Self::Unproven(Some(b)) | Self::Proven(b),
            ) => Self::Unproven(Some(a.max(b))),
        }
    }
}

/// A bend's zone in the flat frame: its region, its edge on the `a` panel's side (`near`) and on
/// the `b` panel's side (`far`), each from the end at the anchors' origin to the other, and the
/// panels on those sides. Its ends join `near[k]` to `far[k]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Zone {
    /// The bend's joint.
    pub joint: JointId,
    /// Its material, in the flat frame.
    pub region: Outline,
    /// Its edge on the `a` panel's side.
    pub near: [Point2; 2],
    /// Its edge on the `b` panel's side.
    pub far: [Point2; 2],
    /// The `a` and `b` panels.
    pub panels: [PanelId; 2],
}

/// What a joint takes from a panel: the region to cut, and the line along which the panel's
/// material ends once it is cut (its tangent line at a bend).
#[derive(Debug, Clone, PartialEq)]
pub struct Trim {
    /// The panel it cuts.
    pub panel: PanelId,
    /// The joint it is for.
    pub joint: JointId,
    /// What it cuts.
    pub region: Outline,
    /// Where the panel's material ends once cut.
    pub line: [Point2; 2],
}

/// How far a joint that closes a loop is from fitting: laid out through the rest of the loop,
/// its second panel lands `distance` (mm) and `angle` (radians) from where the joint itself
/// would put it. A ring of bends and seams never fits; it needs a rip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mismatch {
    /// The joint that closes the loop.
    pub joint: JointId,
    /// How far (mm) its second panel lands from where the joint would put it.
    pub distance: f64,
    /// How far (radians) it is turned from there, from 0 to π.
    pub angle: f64,
}

/// Lays `sheet` out flat.
///
/// Each panel is first put on its neutral surface by its [`Chart`](crate::Chart), within `aim`
/// where the chart follows curves (a cone). The flat frame is the caller's, given by `anchors`:
/// where some panels' neutral charts lie in it. A piece of the flat (the panels a chain of bends
/// and seams holds together) with an anchored panel is laid out from it, where its anchor puts
/// it: every panel the chain reaches is turned and shifted so that each bend's zone fits between
/// its two panels, `θ (R + K T)` wide ([`BendRule::allowance`](crate::BendRule::allowance)) with
/// each anchor its [`Bend::setback`] inside it, and each seam's panels meet edge to edge. Of
/// several anchored panels in one piece, the one with the most material starts it (then the
/// first by name, then by id); a panel whose material is all cut away anchors it as well. A
/// piece with no anchored panel is laid out from its panel with the most material and beside
/// the anchored ones, left to right, their lowest edges level, [`PIECE_GAP`] or ten thicknesses
/// apart; with no anchors at all, the first such piece keeps the flat frame. Nothing depends on
/// the panels' order but the last tie. A joint that closes a loop is laid out once, through the
/// rest of the loop, and reported in [`Development::loops`].
///
/// Each rip cuts its panels back once the pieces are placed (the zones read the panels uncut),
/// and each corner relief is cut where its bends' zones' centre lines cross. A zone's end is
/// straight across, torn along a plane ([`Relief::Tear`]) or follows its panels' outlines
/// ([`Relief::Outline`]); a slot or an obround is cut past an end where the panel runs on.
///
/// # Errors
/// - [`Refusal::NoPanel`] for an anchor on a panel the sheet does not have, and
///   [`Refusal::AnchoredTwice`] for a panel anchored twice;
/// - a panel's chart refusal ([`Refusal::Panel`]), among them a cone flattened past a full
///   turn ([`PanelRefusal::ConeOverlap`](crate::PanelRefusal::ConeOverlap));
///   [`JointRefusal::NoDirection`] where an anchor's direction has no length on the neutral
///   surface or in the flat;
/// - a rip's refusal: [`JointRefusal::RipOffSurface`], [`JointRefusal::RipOffOutline`],
///   [`JointRefusal::RipAgainstOutline`];
/// - a zone end's: [`JointRefusal::TornEnd`], [`JointRefusal::OutlineEnd`],
///   [`JointRefusal::OutlineFit`]; [`JointRefusal::ReliefWidth`] for a slot or an obround no
///   wider than 0 where the panel runs on past the end;
/// - [`Refusal::Corner`] for a corner relief that cannot be cut;
/// - [`SheetCause::CurvedAcross`](crate::SheetCause::CurvedAcross) for a slot or an obround
///   that runs on beside a curved panel;
/// - [`JointRefusal::CrossingsUnresolved`] where the searches for crossings reach
///   [`CROSSING_WORK`];
/// - [`SheetError::Defect`] where a zone, a trim, a ripped panel or a corner relief the layout
///   builds fails its own check.
pub fn develop(
    sheet: &Sheet,
    anchors: &[(PanelId, Rigid2)],
    aim: Aim,
) -> Result<Development, SheetError> {
    let n_panels = sheet.panels().len();
    let mut anchor_of: Vec<Option<Rigid2>> = vec![None; n_panels];
    for &(panel, at) in anchors {
        match anchor_of.get_mut(panel.index()) {
            None => return Err(Refusal::NoPanel(panel).into()),
            Some(Some(_)) => return Err(Refusal::AnchoredTwice(panel).into()),
            Some(slot) => *slot = Some(at),
        }
    }
    let mut budget = Budget::new(CROSSING_WORK);

    // Every panel on its neutral surface, and the joints' anchors with it: from here on the
    // layout works on planar charts.
    let mut flats: Vec<Option<Flat>> = Vec::with_capacity(n_panels);
    let mut deviation = 0.0_f64;
    for (id, panel) in sheet.panel_ids().zip(sheet.panels()) {
        let chart = sheet.chart(id)?;
        let flat = match &panel.region {
            Some(region) => {
                let flat = chart
                    .flatten(region, aim)
                    .map_err(|why| Refusal::Panel { panel: id, why })?;
                deviation = deviation.max(flat.deviation);
                Some(flat)
            }
            None => None,
        };
        flats.push(flat);
    }
    let mut joints = Vec::with_capacity(sheet.joints().len());
    for (id, joint) in sheet.joint_ids().zip(sheet.joints()) {
        let moved = |a: &Anchor| -> Result<Anchor, Refusal> {
            let chart = sheet.chart(a.panel)?;
            let dir = chart
                .push(a.origin, a.dir)
                .normalized()
                .ok_or(Refusal::Joint {
                    joint: id,
                    why: JointRefusal::NoDirection,
                })?;
            Ok(Anchor {
                panel: a.panel,
                origin: chart.point(a.origin),
                dir: *dir,
            })
        };
        joints.push(Joint {
            a: moved(&joint.a)?,
            b: moved(&joint.b)?,
            kind: joint.kind.clone(),
        });
    }

    let thickness = sheet.thickness();
    let offsets: Vec<Option<f64>> = joints
        .iter()
        .map(|j| match &j.kind {
            JointKind::Bend(bend) => {
                Some((sheet.rule().allowance(bend, thickness) - bend.setback(thickness) * 2.0).mm())
            }
            JointKind::Seam => Some(0.0),
            JointKind::Rip(_) => None,
        })
        .collect();
    let mut touching: Vec<Vec<JointId>> = vec![Vec::new(); n_panels];
    for ((id, joint), offset) in sheet.joint_ids().zip(&joints).zip(&offsets) {
        if offset.is_some() {
            for p in [joint.a.panel, joint.b.panel] {
                touching
                    .get_mut(p.index())
                    .ok_or(Refusal::NoPanel(p))?
                    .push(id);
            }
        }
    }

    // Each panel's area once, and the panels ranked by it once: most material first, then by
    // name, then by id.
    let areas: Vec<f64> = flats
        .iter()
        .map(|f| f.as_ref().map_or(0.0, |f| f.outline.area().value))
        .collect();
    let mut ranked: Vec<PanelId> = sheet.panel_ids().collect();
    ranked.sort_by(|&p, &q| {
        let area = |i: PanelId| areas.get(i.index()).copied().unwrap_or(0.0);
        let name = |i: PanelId| sheet.panel(i).map_or("", |x| x.name.as_str());
        area(q)
            .total_cmp(&area(p))
            .then_with(|| name(p).cmp(name(q)))
            .then_with(|| p.cmp(&q))
    });

    let mut walk = Walk {
        joints: &joints,
        offsets: &offsets,
        touching: &touching,
        placements: vec![None; n_panels],
        followed: vec![false; joints.len()],
    };
    let mut pieces = Vec::new();
    for &start in &ranked {
        if let Some(Some(at)) = anchor_of.get(start.index())
            && walk.unplaced(start)
        {
            pieces.push(walk.lay_out(start, *at)?);
        }
    }
    let held = pieces.len().max(1);
    for &start in &ranked {
        if walk.unplaced(start) {
            pieces.push(walk.lay_out(start, Rigid2::IDENTITY)?);
        }
    }
    let Walk {
        placements,
        followed,
        ..
    } = walk;
    let mut placements: Vec<Rigid2> = placements
        .into_iter()
        .zip(sheet.panel_ids())
        .map(|(p, id)| p.ok_or(Refusal::NoPanel(id)))
        .collect::<Result<_, _>>()?;

    let mut panels: Vec<Option<FlatPanel>> = flats
        .into_iter()
        .zip(&placements)
        .map(|(flat, place)| {
            flat.map(|f| FlatPanel {
                outline: f.outline.moved(place),
                from: f
                    .from
                    .into_iter()
                    .map(|l| l.into_iter().map(EdgeFrom::Own).collect())
                    .collect(),
            })
        })
        .collect();

    // The pieces no anchor holds beside those it does, left to right, their lowest edges level.
    let gap = (thickness.mm() * 10.0).max(PIECE_GAP);
    let bounds: Vec<Option<Extent2d>> = pieces
        .iter()
        .map(|piece| piece_bounds(&panels, piece))
        .collect();
    let fixed = bounds
        .iter()
        .take(held)
        .flatten()
        .copied()
        .reduce(Extent2d::union);
    if let Some(first) = fixed {
        let mut x = first.x_max() + gap;
        for (piece, b) in pieces.iter().zip(&bounds).skip(held) {
            let Some(b) = b else { continue };
            let shift = Vec2::new(x - b.x_min(), first.y_min() - b.y_min());
            let by = Rigid2::IDENTITY.shifted(shift);
            for p in piece {
                if let Some(place) = placements.get_mut(p.index()) {
                    *place = place.shifted(shift);
                }
                if let Some(Some(flat)) = panels.get_mut(p.index()) {
                    flat.outline = flat.outline.moved(&by);
                }
            }
            x += b.size().x + gap;
        }
    }

    let mut out = Development {
        placements,
        panels,
        pieces,
        anchored: held,
        zones: Vec::new(),
        trims: Vec::new(),
        loops: Vec::new(),
        cuts: Vec::new(),
        fits: Vec::new(),
        deviation,
    };
    let mut sides: Vec<Vec<RipSide>> = vec![Vec::new(); n_panels];
    for (((id, joint), offset), &followed) in
        sheet.joint_ids().zip(&joints).zip(&offsets).zip(&followed)
    {
        let no_direction = Refusal::Joint {
            joint: id,
            why: JointRefusal::NoDirection,
        };
        let (Some(a), Some(b)) = (out.placement(joint.a.panel), out.placement(joint.b.panel))
        else {
            return Err(Refusal::NoPanel(joint.a.panel).into());
        };
        let frame = JointFrame::from_a(joint, &a).ok_or(no_direction)?;
        if let Some(offset) = offset
            && !followed
        {
            let fits = frame.place_b(joint, *offset).ok_or(no_direction)?;
            out.loops.push(Mismatch {
                joint: id,
                distance: b.point(joint.b.origin).distance(fits.point(joint.b.origin)),
                angle: fits.inverse().then(&b).angle().abs(),
            });
        }
        match &joint.kind {
            JointKind::Bend(bend) => {
                let built = bend_zone(sheet, &out, id, joint, bend, &frame, &mut budget)?;
                out.zones.extend(built.zone);
                out.trims.extend(built.trims);
                out.fits.extend(built.fits);
            }
            JointKind::Rip(rip) => {
                let panels = [joint.a.panel, joint.b.panel];
                let bands = rip_bands(sheet, id, panels, rip)?;
                // Each panel's loops run with its material on the left: the `a` panel's along
                // the rip, the `b` panel's against it.
                for ((band, place), (panel, along)) in bands
                    .iter()
                    .zip([a, b])
                    .zip([(panels[0], true), (panels[1], false)])
                {
                    let Some(band) = band else { continue };
                    if let Some(bound) = band.bound {
                        out.fits.push(Fit {
                            joint: id,
                            what: Fitted::Rip(panel),
                            bound,
                        });
                    }
                    sides
                        .get_mut(panel.index())
                        .ok_or(Refusal::NoPanel(panel))?
                        .push(RipSide::of(id, band, &place, along));
                }
            }
            JointKind::Seam => {}
        }
    }
    for ((id, flat), sides) in sheet.panel_ids().zip(out.panels.iter_mut()).zip(&sides) {
        if let Some(flat) = flat
            && !sides.is_empty()
        {
            *flat = cut_by_rips(id, flat, sides, &mut budget)?;
        }
    }
    for (index, corner) in sheet.corners().iter().enumerate() {
        out.cuts.extend(corner_cut(&out.zones, corner, index)?);
    }
    for cut in sheet.cuts() {
        let place = out
            .placement(cut.panel)
            .ok_or(Refusal::NoPanel(cut.panel))?;
        out.cuts.push(cut.region.moved(&place));
    }
    Ok(out)
}

/// The layout's walk over bends and seams: where each panel is placed, and which joints placed
/// one.
struct Walk<'a> {
    joints: &'a [Joint],
    offsets: &'a [Option<f64>],
    touching: &'a [Vec<JointId>],
    placements: Vec<Option<Rigid2>>,
    followed: Vec<bool>,
}

impl Walk<'_> {
    /// Whether `panel` is not laid out yet.
    fn unplaced(&self, panel: PanelId) -> bool {
        self.placements
            .get(panel.index())
            .is_some_and(Option::is_none)
    }

    /// Lays out the piece that bends and seams hold together with `start`, put at `at`: a
    /// breadth-first walk that places each panel from the first joint that reaches it. Returns
    /// the piece's panels, `start` first.
    fn lay_out(&mut self, start: PanelId, at: Rigid2) -> Result<Vec<PanelId>, Refusal> {
        if let Some(slot) = self.placements.get_mut(start.index()) {
            *slot = Some(at);
        }
        let mut piece = vec![start];
        let mut next = 0;
        while let Some(&panel) = piece.get(next) {
            next += 1;
            let Some(Some(at)) = self.placements.get(panel.index()).copied() else {
                continue;
            };
            let touching = self
                .touching
                .get(panel.index())
                .map_or(&[][..], Vec::as_slice);
            for &j in touching {
                let (Some(joint), Some(Some(offset)), Some(false)) = (
                    self.joints.get(j.index()),
                    self.offsets.get(j.index()).copied(),
                    self.followed.get(j.index()).copied(),
                ) else {
                    continue;
                };
                let (other, placed) = if joint.a.panel == panel {
                    (
                        joint.b.panel,
                        JointFrame::from_a(joint, &at).and_then(|f| f.place_b(joint, offset)),
                    )
                } else {
                    (
                        joint.a.panel,
                        JointFrame::from_b(joint, &at, offset).and_then(|f| f.place_a(joint)),
                    )
                };
                if !self.unplaced(other) {
                    continue;
                }
                let placed = placed.ok_or(Refusal::Joint {
                    joint: j,
                    why: JointRefusal::NoDirection,
                })?;
                if let Some(slot) = self.placements.get_mut(other.index()) {
                    *slot = Some(placed);
                }
                if let Some(f) = self.followed.get_mut(j.index()) {
                    *f = true;
                }
                piece.push(other);
            }
        }
        Ok(piece)
    }
}

/// The box of a piece's material in the flat: its panels' outer loops.
fn piece_bounds(panels: &[Option<FlatPanel>], piece: &[PanelId]) -> Option<Extent2d> {
    piece
        .iter()
        .filter_map(|p| panels.get(p.index())?.as_ref())
        .flat_map(|f| f.outline.outer().iter().filter_map(Segment::bounds))
        .reduce(Extent2d::union)
}

/// What [`bend_zone`] builds for one bend.
struct Built {
    zone: Option<Zone>,
    trims: Vec<Trim>,
    fits: Vec<Fit>,
}

/// A bend's zone, and what it takes from its panels: each panel's band from its tangent line
/// across its anchor and a thickness past it, along the zone and, where the panel's tail is
/// trimmed or nothing of it lies beyond an end in the band, past that end; with the slots and
/// obrounds cut past an end where the panel runs on.
fn bend_zone(
    sheet: &Sheet,
    dev: &Development,
    id: JointId,
    joint: &Joint,
    bend: &Bend,
    frame: &JointFrame,
    budget: &mut Budget,
) -> Result<Built, SheetError> {
    let thickness = sheet.thickness();
    let rule = sheet.rule();
    let width = rule.allowance(bend, thickness).mm();
    let setback = bend.setback(thickness).mm();
    let refused = |why: JointRefusal| Refusal::Joint { joint: id, why };
    let unresolved = |Unresolved| refused(JointRefusal::CrossingsUnresolved);
    // Across the joint, from the `a` anchor: the `a` panel's tangent line, then the zone, then
    // the `b` panel's tangent line.
    let (near_line, far_line) = (-setback, width - setback);
    let (near, far) = (bend.ends.near, bend.ends.far);
    let outline = |p: PanelId| dev.panel(p).map(|f| &f.outline);
    let mut fits = Vec::new();
    let zone = if width > 0.0 && (near.1 > near.0 || far.1 > far.0) {
        let (n0, n1, f0, f1) = (
            frame.at(near.0, near_line),
            frame.at(near.1, near_line),
            frame.at(far.0, far_line),
            frame.at(far.1, far_line),
        );
        // Each end straight across, torn along its plane, or following the panels' outlines,
        // with how near it is to what it follows.
        let mut end = |relief: Relief, k: usize, (from, to): (f64, f64)| {
            let (segs, bound) = match relief {
                Relief::Tear { normal, offset } => {
                    let (segs, bound) =
                        torn(bend, thickness, rule, frame, (normal, offset), (from, to))
                            .map_err(refused)?;
                    (segs, Some(bound))
                }
                Relief::Outline => outline_end(
                    bend,
                    thickness,
                    rule,
                    frame,
                    (outline(joint.a.panel), outline(joint.b.panel)),
                    (from, to),
                    budget,
                )
                .map_err(refused)?,
                _ => (
                    vec![Segment::Line {
                        start: frame.at(from, near_line),
                        end: frame.at(to, far_line),
                    }],
                    None,
                ),
            };
            if let Some(bound) = bound {
                fits.push(Fit {
                    joint: id,
                    what: Fitted::ZoneEnd(k),
                    bound,
                });
            }
            Ok::<_, Refusal>(segs)
        };
        // Along the `a` side, up the end, back along the `b` side and down the start; an edge
        // of no length (a torn end's) left out.
        let up = end(bend.relief.1, 1, (near.1, far.1))?;
        let down = end(bend.relief.0, 0, (near.0, far.0))?;
        let segs: Vec<Segment> = core::iter::once(Segment::Line { start: n0, end: n1 })
            .chain(up)
            .chain(core::iter::once(Segment::Line { start: f1, end: f0 }))
            .chain(down.iter().rev().map(Segment::reversed))
            .filter(|s| !matches!(s, Segment::Line { start, end } if start == end))
            .collect();
        let region = Outline::of_segments(segs, Vec::new()).map_err(|e| {
            SheetError::Defect(SheetDefect::Zone {
                joint: id,
                fault: e.fault,
            })
        })?;
        Some(Zone {
            joint: id,
            region,
            near: [n0, n1],
            far: [f0, f1],
            panels: [joint.a.panel, joint.b.panel],
        })
    } else {
        None
    };

    let depth = setback + thickness.mm().max(REACH_TOL);
    // Where each end of the zone lies across the joint: on the line from its end on the `a`
    // panel's tangent line to its end on the `b` panel's, carried on across both bands.
    let end_at = |(n, f): (f64, f64), across: f64| {
        if far_line - near_line > ZONE_WIDTH_TOL {
            n + (f - n) * (across - near_line) / (far_line - near_line)
        } else {
            n
        }
    };
    let starts = (near.0, far.0);
    let ends = (near.1, far.1);
    let relieved = |r: Relief| matches!(r, Relief::Notch | Relief::Outline | Relief::Tear { .. });
    let bands = [
        (joint.a.panel, near, near_line, depth, bend.tails.0),
        (joint.b.panel, far, far_line, -depth, bend.tails.1),
    ];
    let mut trims = Vec::new();
    for (panel, (u0, u1), line, depth, tail) in bands {
        let Some(flat) = dev.panel(panel) else {
            continue;
        };
        // The band's ends run on past the panel wherever nothing of the panel lies beyond them in
        // the band: always for a trimmed tail, and for a kept one where the panel ends with the
        // zone. Either way the cut is the same, and an end left on the panel's own edge would be
        // a rounding away from it, for the planar booleans to trip on.
        let reach = reach(flat);
        let extent = match tail {
            Tail::Trim => None,
            Tail::Keep => {
                band_extent(&flat.outline, frame, line, depth, budget).map_err(unresolved)?
            }
        };
        // At an end that follows the panels' outlines, the panel's side there bounds what the
        // zone takes: the band runs just past that side, square across, and no further, so that
        // whatever of the panel lies on beyond a gap (a notch in the edge) keeps its band.
        let mut side = |relief: Relief, u: f64, way: f64| match (relief, tail) {
            (Relief::Outline, Tail::Keep) => {
                Ok(
                    side_reach(&flat.outline, frame, (line, depth), u, way, budget)
                        .map_err(refused)?
                        .map(|(x, y)| (x + way * REACH_TOL, y + way * REACH_TOL)),
                )
            }
            _ => Ok::<_, Refusal>(None),
        };
        let sides = (
            side(bend.relief.0, u0, -1.0)?,
            side(bend.relief.1, u1, 1.0)?,
        );
        // A panel that runs on past an end by less than the bend relief's width keeps none of
        // it in its band: left, it would lie against the zone's end, face on face (the pin's
        // #24302, `add_zone`'s `narrow`).
        let narrow = |relief: Relief, run_on: f64| match relief {
            Relief::Slot { width, .. } | Relief::Obround { width, .. } => {
                width.mm() > 0.0 && run_on < width.mm() + EDGE_TOL
            }
            _ => false,
        };
        let (s0, s1) = match (tail, extent) {
            (Tail::Trim, _) => (u0.min(u1) - reach, u0.max(u1) + reach),
            (Tail::Keep, None) => continue,
            (Tail::Keep, Some((lo, hi))) => (
                sides.0.map_or_else(
                    || {
                        if lo >= u0 - EDGE_TOL
                            || relieved(bend.relief.0)
                            || narrow(bend.relief.0, u0 - lo)
                        {
                            u0 - reach
                        } else {
                            u0
                        }
                    },
                    |(x, y)| x.min(y),
                ),
                sides.1.map_or_else(
                    || {
                        if hi <= u1 + EDGE_TOL
                            || relieved(bend.relief.1)
                            || narrow(bend.relief.1, hi - u1)
                        {
                            u1 + reach
                        } else {
                            u1
                        }
                    },
                    |(x, y)| x.max(y),
                ),
            ),
        };
        if s1 > s0 {
            // Past each end by what the tail asks, along the end's own line; just past a side
            // the end follows, on each of the band's lines (`far` its far one).
            let (e0, e1) = (s0 - u0, s1 - u1);
            let on = |(x, y): (f64, f64), far: bool| if far { y } else { x };
            let at_start = |far: bool| {
                let across = if far { line + depth } else { line };
                sides
                    .0
                    .map_or_else(|| end_at(starts, across) + e0, |s| on(s, far))
            };
            let at_end = |far: bool| {
                let across = if far { line + depth } else { line };
                sides
                    .1
                    .map_or_else(|| end_at(ends, across) + e1, |s| on(s, far))
            };
            let corners = [
                frame.at(at_start(false), line),
                frame.at(at_end(false), line),
                frame.at(at_end(true), line + depth),
                frame.at(at_start(true), line + depth),
            ];
            let region = Outline::of_segments(polygon(&corners), Vec::new()).map_err(|e| {
                SheetError::Defect(SheetDefect::Trim {
                    joint: id,
                    panel,
                    fault: e.fault,
                })
            })?;
            let [c0, c1, ..] = corners;
            trims.push(Trim {
                panel,
                joint: id,
                region,
                line: [c0, c1],
            });
        }
        // A bend relief where the panel runs on past an end: a slot past the end, from inside
        // the panel's tangent line out through the band, and on beside the zone and the other
        // panel as far as that panel reaches across the joint, and the slot's width further, so
        // that whatever of this panel lies beside them in the flat lets them go. Only what runs
        // on inside the band takes one: an edge along the tangent line runs beside the zone.
        if extent.is_none()
            || !matches!(
                (bend.relief.0, bend.relief.1),
                (Relief::Slot { .. } | Relief::Obround { .. }, _)
                    | (_, Relief::Slot { .. } | Relief::Obround { .. })
            )
        {
            continue;
        }
        let sign = depth.signum();
        let inner = band_extent(
            &flat.outline,
            frame,
            line + sign * 2.0 * EDGE_TOL,
            depth - sign * 2.0 * EDGE_TOL,
            budget,
        )
        .map_err(unresolved)?;
        let Some((lo, hi)) = inner else { continue };
        let (other, beyond) = if depth > 0.0 {
            (&joint.b, far_line)
        } else {
            (&joint.a, near_line)
        };
        let original = sheet.joint(id).ok_or(Refusal::NoJoint(id))?;
        let anchor = if depth > 0.0 {
            &original.b
        } else {
            &original.a
        };
        for (relief, u, out_dir) in [(bend.relief.0, u0, -1.0), (bend.relief.1, u1, 1.0)] {
            let (w, d, round) = match relief {
                Relief::Slot { width, depth } => (width.mm(), depth.mm(), false),
                Relief::Obround { width, depth } => (width.mm(), depth.mm(), true),
                _ => continue,
            };
            let runs_on = if out_dir < 0.0 {
                lo < u - w - EDGE_TOL
            } else {
                hi > u + w + EDGE_TOL
            };
            if !runs_on {
                continue;
            }
            if w.is_nan() || w <= 0.0 {
                return Err(refused(JointRefusal::ReliefWidth).into());
            }
            let across = panel_across(sheet, other.panel, anchor)?;
            let (s0, s1) = if out_dir < 0.0 {
                (u - w, u)
            } else {
                (u, u + w)
            };
            // The other panel's anchor lies its setback back across the zone from its tangent
            // line.
            let past = beyond + sign * (across - setback + w);
            let l1 = if depth > 0.0 {
                (line + depth).max(past)
            } else {
                (line + depth).min(past)
            };
            let l0 = line - sign * d.max(0.0);
            let corners = [
                frame.at(s0, l0),
                frame.at(s1, l0),
                frame.at(s1, l1),
                frame.at(s0, l1),
            ];
            let outline = if round {
                obround(frame, (s0, s1), (l0, l1), sign)
            } else {
                polygon(&corners)
            };
            let region = Outline::of_segments(outline, Vec::new()).map_err(|e| {
                SheetError::Defect(SheetDefect::Trim {
                    joint: id,
                    panel,
                    fault: e.fault,
                })
            })?;
            let [c0, c1, ..] = corners;
            trims.push(Trim {
                panel,
                joint: id,
                region,
                line: [c0, c1],
            });
        }
    }
    Ok(Built { zone, trims, fits })
}

/// How far a panel's material reaches: the diagonal of its outer loop's box, which bounds how
/// far along a joint a band must run to pass it.
fn reach(flat: &FlatPanel) -> f64 {
    flat.outline
        .outer()
        .iter()
        .filter_map(Segment::bounds)
        .reduce(Extent2d::union)
        .map_or(0.0, |b| b.size().length())
}

/// Where `outline`'s outer loop lies along the joint inside the band from `line` to
/// `line + depth` across it (and [`EDGE_TOL`] past each): the least and the greatest of its
/// points there, in the frame's `along`. `None` where nothing of it lies in the band.
///
/// A line is clipped to the band. An arc gives its ends, its circle's points furthest along the
/// joint and against it that it passes, and where it meets the band's lines, each in closed
/// form. Any other curve whose control points' box keeps out of the band gives nothing; one
/// whose box reaches into it gives its ends inside the band, its points square to the joint
/// inside it ([`square_to`]), and where it crosses the band's lines ([`crossings`]).
///
/// # Errors
/// [`Unresolved`] where a curve's search reaches its limit.
fn band_extent(
    outline: &Outline,
    frame: &JointFrame,
    line: f64,
    depth: f64,
    budget: &mut Budget,
) -> Result<Option<(f64, f64)>, Unresolved> {
    let (lo, hi) = (
        line.min(line + depth) - EDGE_TOL,
        line.max(line + depth) + EDGE_TOL,
    );
    let inside = |v: f64| (lo..=hi).contains(&v);
    let mut extent: Option<(f64, f64)> = None;
    let mut take = |u: f64| extent = Some(extent.map_or((u, u), |(a, b)| (a.min(u), b.max(u))));
    let (along, toward_b) = (*frame.along(), *frame.toward_b());
    for s in outline.outer() {
        match *s {
            Segment::Line { start, end } => {
                let ((u_a, v_a), (u_b, v_b)) = (frame.read(start), frame.read(end));
                let (t0, t1) = (v_a.min(v_b).max(lo), v_a.max(v_b).min(hi));
                if t0 <= t1 {
                    let at = |v: f64| {
                        if v_a == v_b {
                            u_a
                        } else {
                            u_a + (u_b - u_a) * (v - v_a) / (v_b - v_a)
                        }
                    };
                    if v_a == v_b {
                        take(u_a);
                        take(u_b);
                    } else {
                        take(at(t0));
                        take(at(t1));
                    }
                }
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [radius, a0, sweep] = arc_angles(centre, start, end, sense);
                let on_arc = |d: Vec2| {
                    sweep.abs() >= TAU
                        || ((fmath::atan2(d.y, d.x) - a0) * sweep.signum()).rem_euclid(TAU)
                            <= sweep.abs()
                };
                for p in [start, end] {
                    let (u, v) = frame.read(p);
                    if inside(v) {
                        take(u);
                    }
                }
                let (u_c, v_c) = frame.read(centre);
                for d in [along, -along] {
                    if on_arc(d) && inside(v_c) {
                        take(u_c + d.dot(along) * radius);
                    }
                }
                // The circle meets the line `level` across the joint `half` either way along
                // it from the centre's foot there.
                for level in [lo, hi] {
                    let off = level - v_c;
                    if off.abs() > radius {
                        continue;
                    }
                    let half = (radius * radius - off * off).sqrt();
                    for k in [-1.0, 1.0] {
                        if on_arc(toward_b * off + along * (half * k)) {
                            take(u_c + half * k);
                        }
                    }
                }
            }
            _ => {
                let mut vs = s.control_points().into_iter().map(|p| frame.read(p).1);
                let first = vs.next().unwrap_or(f64::NAN);
                let (v_min, v_max) = vs.fold((first, first), |(a, b), v| (a.min(v), b.max(v)));
                if v_max < lo || v_min > hi {
                    continue;
                }
                let square = square_to(s, along, budget)?;
                for p in [s.start(), s.end()]
                    .into_iter()
                    .chain(square.into_iter().map(|t| s.at(t)))
                {
                    let (u, v) = frame.read(p);
                    if inside(v) {
                        take(u);
                    }
                }
                for level in [lo, hi] {
                    let edge = line_past(s, frame.origin(), along, toward_b, level);
                    for c in crossings(&[edge], core::slice::from_ref(s), budget)? {
                        take(frame.read(c.at).0);
                    }
                }
            }
        }
    }
    Ok(extent)
}
