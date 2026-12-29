// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09 (`feature-sheet-metal` `flat/perforation.rs`).
//! What a perforation field's holes take out of a sheet metal part (#24355, #23998): each hole's
//! volume, the area its walls add to the part's faces less the area it opens in them, its
//! centroid, and its inertia about that centroid at unit density. The holes are not cut into
//! the body: an application takes them off the body's measure. A field may be cut into the solid
//! instead ([`cut_holes`] says which holes go through which panel); the application's solid then
//! has those, and only the others' masses are taken off it.
//!
//! A hole is a circle in the developed flat. On a flat panel it is a cylinder through the
//! thickness. A bend made after the field runs through it, as a press brake bends perforated
//! stock, and the hole bends with it: its part in the bend is the bend's own map of that part of
//! the flat ([`Bent::point`]), and the rest lies on the two panels ([`FoldedPanel::point`]). A
//! hole beside a bend's end, level with its zone, is on a panel, and one on a tab a cut left of a
//! zone rides flat with the tab's panel.
//!
//! Each part is integrated in the bend's coordinates: along the joint, across the zone and
//! through the thickness. A bend's map is linear along the joint, and its volume grows linearly
//! through the thickness, so a three-point Gauss rule is exact in both. Across the zone the
//! hole's chord is `r cos θ` where `w = c + r sin θ`, which leaves an analytic integrand;
//! composite Gauss-Legendre takes it to round-off. Nothing is tessellated. Which panel's material
//! holds a hole's centre is decided exactly (the loops' even-odd rule); how near a zone's edge
//! comes to it, on the edge's own curve (a line or an arc in closed form, any other curve by the
//! roots of its distance's derivative).
//!
//! | pin | here |
//! |---|---|
//! | `HolePanel { planar, place: Option<(Rigid3, Rigid2)> }` | the [`Fold`]'s own panels: a plane's [`FoldedPanel::point`] places the hole; any other surface is [`HoleRefusal::OnRoll`] |
//! | `HoleBend { zone, bent, tabs: Vec<(Region2, usize)> }` | [`HoleBend`] with [`Outline`]s and [`PanelId`]s |
//! | a hole `(Vec2, f64)`; a field hole `((Vec2, f64), u64, bool)` | [`Circle`]; [`FieldHole`] with [`FieldCut`] for the flag |
//! | `cut_out`: two half arcs by angle | two half [`Segment::Arc`]s by their ends, clockwise |
//! | `closest_param` of a segment | the crate's nearest point on the segment's own curve, under [`HOLE_WORK`]: [`HoleRefusal::Undecided`] past it |
//! | `cylinder` from a chart frame and the inertia turned as `L G Lᵀ` | the cylinder's inertia by its axis alone, `a (I − z zᵀ) + b z zᵀ`: the same tensor, read without the frame's `x` and `y` |

use core::f64::consts::PI;
use std::collections::{BTreeMap, HashMap};

use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use crate::cross::{loop_holds, nearest};
use crate::develop::Zone;
use crate::fold::{Bent, Fold, FoldedPanel};
use crate::holes::Circle;
use crate::outline::Outline;
use crate::rigid::Rigid3;
use crate::sheet::PanelId;
use crate::surface::Surface;
use scx_planar::Segment;

/// A 3 × 3 tensor, row by row.
pub type Tensor3 = [[f64; 3]; 3];

/// What one hole takes out of the body, at unit density.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoleMass {
    /// Its volume.
    pub volume: f64,
    /// The area its walls add to the body's faces, less the area it opens in them.
    pub area: f64,
    /// Its centroid.
    pub centroid: Point3,
    /// Its inertia about its centroid, row by row.
    pub inertia: Tensor3,
}

/// A bend's zone that holes may reach: the zone in the flat, its bend in space, and the tabs
/// the cuts left of the zone, each with the panel it lies flat with.
#[derive(Debug, Clone, PartialEq)]
pub struct HoleBend {
    /// The zone in the flat.
    pub zone: Zone,
    /// Its bend in space.
    pub bent: Bent,
    /// The tabs, each with its panel.
    pub tabs: Vec<(Outline, PanelId)>,
}

/// Whether a field's holes are cut into the solid or taken off its measure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FieldCut {
    /// The solid has the holes (`cut: model`): those [`cut_holes`] places go through it.
    Solid,
    /// The holes are only taken off the body's measure ([`hole_masses`]).
    Measure,
}

/// A hole of a perforation field: its circle in the flat, its field, and whether the field is
/// cut into the solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FieldHole {
    /// The circle in the developed flat.
    pub circle: Circle,
    /// The field it belongs to.
    pub field: u64,
    /// Whether its field is cut into the solid.
    pub cut: FieldCut,
}

/// A hole that goes through the solid ([`cut_holes`]): the panel it goes through and its
/// outline in the flat, a cut-out's loop (two half circles, clockwise: a whole circle's ends
/// would be one vertex).
#[derive(Debug, Clone, PartialEq)]
pub struct CutHole {
    /// The panel it goes through.
    pub panel: PanelId,
    /// Its loop in the flat.
    pub outline: Vec<Segment>,
}

/// Why the holes' masses, or the holes cut into the solid, are not found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum HoleRefusal {
    /// The thickness is not a positive number.
    Thickness,
    /// A hole's centre or radius is not a number, or its radius is not positive.
    Hole,
    /// A hole's centre lies in no panel's material, or on a panel the fold does not have.
    NoPanel,
    /// A hole lies on a panel that is not on a plane (a roll or a cone): not supported yet.
    OnRoll,
    /// A bend's end runs through a hole: not supported yet.
    AcrossBendEnd,
    /// Two bends reach one hole: not supported yet.
    TwoBends,
    /// A bend's map cannot place a point of a hole in it.
    Unreadable,
    /// A hole in a bend has no volume.
    NoVolume,
    /// How near a loop comes to a hole was not settled within [`HOLE_WORK`].
    Undecided,
    /// Holes of the two fields `fields` (sorted) go into the solid and meet there
    /// ([`cut_holes`]).
    Meet {
        /// The two fields.
        fields: [u64; 2],
    },
    /// A hole of the field `field` goes into the solid and meets a keep-out region there
    /// ([`cut_holes`]).
    KeepOut {
        /// The field.
        field: u64,
    },
}

/// The work (segment searches) one call may spend finding how near loops come to holes.
pub const HOLE_WORK: u64 = 1 << 24;

/// How near (mm) a hole in the solid may come to another hole or a keep-out region and still be
/// clear of it: nearer, the two would share a point, which the solid cannot have (the pin's).
pub const TOUCH: f64 = 1e-6;

/// Three-point Gauss-Legendre nodes and weights on [−1, 1]: exact up to degree five.
const GAUSS_3: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_4, 5.0 / 9.0),
    (0.0, 8.0 / 9.0),
    (0.774_596_669_241_483_4, 5.0 / 9.0),
];

use scx_num::consts::GAUSS_LEGENDRE_8 as GAUSS_8;

/// Gauss panels across a hole's part in a bend, and round its walls there (the pin's).
const PANELS: usize = 8;

/// The part of a hole thinner than this fraction of its radius is no part (the pin's).
const SLIVER: f64 = 1e-12;

/// The holes of a sheet laid out flat, `t` thick: every hole a cylinder through the flat, whose
/// plane lies in space at `flat` (its `z` the way into the material).
///
/// # Errors
/// [`HoleRefusal::Thickness`] when `t` is not a positive number, and [`HoleRefusal::Hole`]
/// when a hole's centre or radius is not a number or its radius is not positive.
pub fn flat_hole_masses(
    flat: &Rigid3,
    holes: &[Circle],
    t: f64,
) -> Result<Vec<HoleMass>, HoleRefusal> {
    if !(t.is_finite() && t > 0.0) {
        return Err(HoleRefusal::Thickness);
    }
    if !holes.iter().all(readable) {
        return Err(HoleRefusal::Hole);
    }
    Ok(holes
        .iter()
        .map(|h| {
            let at = flat.point(Point3::new(h.centre.x, h.centre.y, 0.0));
            cylinder(at, flat.z(), h.radius, t)
        })
        .collect())
}

/// The holes of a folded sheet, `t` thick, as circles in the developed flat: what each takes
/// out of the body. `fold` places the panels; `material` is each panel's material in the flat
/// (with the loose pieces in the panels they lie in), and `bends` the bends' zones. A zone with
/// no length or no width, or a bend that does not turn, is no zone a hole can reach.
///
/// # Errors
/// [`HoleRefusal`]: a thickness that is not a positive number, a hole whose centre or radius
/// is not a number or whose radius is not positive, a hole on no panel, a search past
/// [`HOLE_WORK`], and (not supported yet) a hole on a roll, a hole across a bend's end and a
/// hole two bends reach.
pub fn hole_masses(
    fold: &Fold,
    material: &[(PanelId, Outline)],
    bends: &[HoleBend],
    holes: &[Circle],
    t: f64,
) -> Result<Vec<HoleMass>, HoleRefusal> {
    if !(t.is_finite() && t > 0.0) {
        return Err(HoleRefusal::Thickness);
    }
    if !holes.iter().all(readable) {
        return Err(HoleRefusal::Hole);
    }
    let zones: Vec<BendZone> = bends.iter().filter_map(BendZone::new).collect();
    let mut budget = Budget::new(HOLE_WORK);
    let mut out = Vec::with_capacity(holes.len());
    for h in holes {
        let (c, r) = (h.centre, h.radius);
        match place(&zones, material, c, r, &mut budget)? {
            // A tab is laid out with its panel and folds with it.
            Place::Panel(i) | Place::Tab(i) => {
                let p = flat_panel(fold, i)?;
                let at = p.point(c, 0.0);
                let deeper = p.point(c, 1.0) - at;
                out.push(cylinder(at, deeper, r, t));
            }
            Place::Bend(zone) => {
                if !zone.holds_along(c, r) {
                    return Err(HoleRefusal::AcrossBendEnd);
                }
                let [a, b] = zone.panels;
                out.push(zone.bent_hole(c, r, t, flat_panel(fold, a)?, flat_panel(fold, b)?)?);
            }
            Place::TwoBends => return Err(HoleRefusal::TwoBends),
        }
    }
    Ok(out)
}

/// The holes of a sheet's perforation fields that go into its solid ([`FieldCut::Solid`]),
/// each as the panel it goes through and its outline in the flat (a cut-out's loop: two half
/// circles, clockwise), else `None`. A hole of such a field goes through its panel when it lies
/// in a flat panel's material clear of every bend's zone, as [`hole_masses`] places it. One a
/// bend reaches, one on a tab, on a roll or on no panel stays out of the solid, and its mass is
/// [`hole_masses`]'s. Linear in the holes for each size of hole among them (radii within a
/// factor of two): a hole is compared only with the holes of its size and wider ones near it,
/// so a few wide holes never widen the search among many narrow ones.
///
/// # Errors
/// [`HoleRefusal::Hole`] for a hole that is not one; [`HoleRefusal::Meet`] when holes of two
/// fields go into the solid and meet or touch there (within [`TOUCH`]), which the solid cannot
/// have; [`HoleRefusal::KeepOut`] when one meets or touches a region of `keep_out` (a bead's
/// footprint); and [`HoleRefusal::Undecided`] past [`HOLE_WORK`].
pub fn cut_holes(
    fold: &Fold,
    material: &[(PanelId, Outline)],
    bends: &[HoleBend],
    holes: &[FieldHole],
    keep_out: &[Outline],
) -> Result<Vec<Option<CutHole>>, HoleRefusal> {
    if !holes.iter().all(|h| readable(&h.circle)) {
        return Err(HoleRefusal::Hole);
    }
    let zones: Vec<BendZone> = bends.iter().filter_map(BendZone::new).collect();
    let mut budget = Budget::new(HOLE_WORK);
    let mut out = Vec::with_capacity(holes.len());
    for h in holes {
        let (c, r) = (h.circle.centre, h.circle.radius);
        let on = match (h.cut, place(&zones, material, c, r, &mut budget)) {
            (FieldCut::Solid, Ok(Place::Panel(i))) if flat_panel(fold, i).is_ok() => Some(i),
            (_, Err(HoleRefusal::Undecided)) => return Err(HoleRefusal::Undecided),
            _ => None,
        };
        if on.is_some() {
            for k in keep_out {
                if overlaps(k, c, r + TOUCH, &mut budget)? {
                    return Err(HoleRefusal::KeepOut { field: h.field });
                }
            }
        }
        out.push(on);
    }
    meetings(holes, &out)?;
    Ok(out
        .into_iter()
        .zip(holes)
        .map(|(on, h)| {
            on.map(|panel| CutHole {
                panel,
                outline: cut_out(h.circle.centre, h.circle.radius),
            })
        })
        .collect())
}

/// [`HoleRefusal::Meet`] for two fields' holes in the solid that meet, found from the narrower
/// of the two: each hole is compared with those of its own size and each wider one (radii
/// within a factor of two) in its own and the neighbouring cells of that size's grid. A size's
/// cells are as wide as its widest hole and the contact distance, so two holes that touch lie at
/// most a cell apart.
fn meetings(holes: &[FieldHole], on: &[Option<PanelId>]) -> Result<(), HoleRefusal> {
    let cut: Vec<(Point2, f64, u64)> = holes
        .iter()
        .zip(on)
        .filter(|(_, on)| on.is_some())
        .map(|(h, _)| (h.circle.centre, h.circle.radius, h.field))
        .collect();
    #[allow(clippy::cast_possible_truncation)]
    let size = |r: f64| fmath::log2(r).floor() as i32;
    #[allow(clippy::cast_possible_truncation)]
    let key = |p: Point2, cell: f64| ((p.x / cell).floor() as i64, (p.y / cell).floor() as i64);
    let mut grids: BTreeMap<i32, SizeGrid> = BTreeMap::new();
    for h in &cut {
        let (cell, _) = grids
            .entry(size(h.1))
            .or_insert_with(|| (TOUCH, HashMap::new()));
        *cell = cell.max(2.0 * h.1 + TOUCH);
    }
    for (k, h) in cut.iter().enumerate() {
        if let Some((cell, grid)) = grids.get_mut(&size(h.1)) {
            grid.entry(key(h.0, *cell)).or_default().push(k);
        }
    }
    for (k, &(c, r, field)) in cut.iter().enumerate() {
        let own = size(r);
        for (&wide, (cell, grid)) in grids.range(own..) {
            let (i, j) = key(c, *cell);
            for di in -1..=1 {
                for dj in -1..=1 {
                    for &o in grid.get(&(i + di, j + dj)).into_iter().flatten() {
                        let Some(&(oc, or, other)) = cut.get(o) else {
                            continue;
                        };
                        // Two holes of one size are compared once, from the first.
                        if (wide > own || o > k)
                            && other != field
                            && c.distance(oc) <= r + or + TOUCH
                        {
                            let fields = [field.min(other), field.max(other)];
                            return Err(HoleRefusal::Meet { fields });
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// The hole of radius `r` round `c` as a cut-out's loop: two half circles, clockwise.
fn cut_out(c: Point2, r: f64) -> Vec<Segment> {
    let (east, west) = (Point2::new(c.x + r, c.y), Point2::new(c.x - r, c.y));
    let half = |start: Point2, end: Point2| Segment::Arc {
        centre: c,
        start,
        end,
        sense: Sense::Reversed,
    };
    vec![half(east, west), half(west, east)]
}

/// One size of hole's grid in [`cut_holes`]: its cells' width, and the holes in each cell by
/// their place among the holes cut into the solid.
type SizeGrid = (f64, HashMap<(i64, i64), Vec<usize>>);

/// Panel `i` folded, when it lies on a plane.
fn flat_panel(fold: &Fold, i: PanelId) -> Result<&FoldedPanel, HoleRefusal> {
    let p = fold.panel(i).ok_or(HoleRefusal::NoPanel)?;
    match p.surface() {
        Surface::Plane => Ok(p),
        _ => Err(HoleRefusal::OnRoll),
    }
}

/// Where a hole lies in a sheet's flat (see [`place`]).
enum Place<'z, 'a> {
    /// In panel `.0`'s material, clear of every bend's zone.
    Panel(PanelId),
    /// On a tab a cut left of a zone, flat with panel `.0`.
    Tab(PanelId),
    /// A bend runs through it.
    Bend(&'z BendZone<'a>),
    /// Two bends reach it.
    TwoBends,
}

/// Where the hole of radius `r` round `c` lies: on the panel whose material holds its centre
/// when no zone reaches it, on a tab of a zone, or in a bend.
///
/// # Errors
/// [`HoleRefusal::NoPanel`] when no zone reaches it and no panel's material holds its centre;
/// [`HoleRefusal::Undecided`] past the budget.
fn place<'z, 'a>(
    zones: &'z [BendZone<'a>],
    material: &[(PanelId, Outline)],
    c: Point2,
    r: f64,
    budget: &mut Budget,
) -> Result<Place<'z, 'a>, HoleRefusal> {
    let mut reached = Vec::new();
    for z in zones {
        if let Some(reach) = z.reach(c, r, budget)? {
            reached.push((z, reach));
        }
    }
    Ok(match reached.as_slice() {
        [] => {
            let (i, _) = material
                .iter()
                .find(|(_, g)| region_holds(g, c))
                .ok_or(HoleRefusal::NoPanel)?;
            Place::Panel(*i)
        }
        [(_, Reach::Tab(i))] => Place::Tab(*i),
        [(zone, Reach::Bends)] => Place::Bend(zone),
        _ => Place::TwoBends,
    })
}

/// Whether a hole is one: its centre a point and its radius a positive number.
fn readable(h: &Circle) -> bool {
    h.centre.x.is_finite() && h.centre.y.is_finite() && h.radius.is_finite() && h.radius > 0.0
}

/// A hole of radius `r` through a flat panel: a cylinder from `at` on the panel's surface, `t`
/// deep along the unit `deeper`. Its inertia about its centroid is `V (3r² + t²) / 12` across
/// its axis and `V r² / 2` about it: `a (I − z zᵀ) + b z zᵀ` for the axis `z`.
fn cylinder(at: Point3, deeper: Vec3, r: f64, t: f64) -> HoleMass {
    let disk = PI * r * r;
    let volume = disk * t;
    let across = volume * (3.0 * r * r + t * t) / 12.0;
    let about = volume * r * r / 2.0;
    let z = [deeper.x, deeper.y, deeper.z];
    let mut inertia = [[0.0; 3]; 3];
    for (i, row) in inertia.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            let zz = z.get(i).copied().unwrap_or(0.0) * z.get(j).copied().unwrap_or(0.0);
            let eye = if i == j { 1.0 } else { 0.0 };
            *cell = across * (eye - zz) + about * zz;
        }
    }
    HoleMass {
        volume,
        area: 2.0 * PI * r * t - 2.0 * disk,
        centroid: at + deeper * (t / 2.0),
        inertia,
    }
}

/// A bend's zone in the flat with the bend in space: the zone's edge on its `a` panel's side
/// (its start and the way along it), the way across toward the `b` panel, how far along the
/// joint both its edges run, how wide the zone is across (the bend's allowance) and the radius
/// that width wraps onto, the panels on its two sides, the bend, the zone's region of the flat
/// and its box, and the tabs the cuts left of it with the panel each rides with.
struct BendZone<'a> {
    start: Point2,
    along: Vec2,
    across: Vec2,
    span: (f64, f64),
    width: f64,
    neutral: f64,
    panels: [PanelId; 2],
    bent: Bent,
    region: &'a Outline,
    region_box: Option<Extent2d>,
    tabs: &'a [(Outline, PanelId)],
}

/// What a bend's zone is to a hole that reaches into it.
enum Reach {
    /// The zone bends the hole with it.
    Bends,
    /// The hole is on a tab of the zone, which lies flat with panel `.0`.
    Tab(PanelId),
}

impl<'a> BendZone<'a> {
    fn new(b: &'a HoleBend) -> Option<Self> {
        let z = &b.zone;
        let ([n0, n1], [f0, f1]) = (z.near, z.far);
        let start = n0;
        let along = *(n1 - n0).normalized()?;
        let left = along.perp();
        let across = if (f0 - start).dot(left) < 0.0 {
            -left
        } else {
            left
        };
        let width = (f0 - start).dot(across);
        let neutral = width / b.bent.angle().abs();
        if !(width > 0.0 && neutral.is_finite() && neutral > 0.0) {
            return None;
        }
        // Along the joint, where both of the zone's edges run.
        let a = |p: Point2| (p - start).dot(along);
        let span = (a(n0).max(a(f0)), a(n1).min(a(f1)));
        Some(Self {
            start,
            along,
            across,
            span,
            width,
            neutral,
            panels: z.panels,
            bent: b.bent,
            region: &z.region,
            region_box: outline_box(&z.region),
            tabs: &b.tabs,
        })
    }

    /// A point of the flat as its distance along the zone's `a` edge and across toward its `b`
    /// edge.
    fn coords(&self, p: Point2) -> (f64, f64) {
        (
            (p - self.start).dot(self.along),
            (p - self.start).dot(self.across),
        )
    }

    /// What the zone is to the hole of radius `r` round `c`: nothing when the hole keeps clear of
    /// the zone's region, its ends included, as one beside an end of the bend, level with its
    /// zone, does; the tab it is on when that is a tab of the zone; else the bend. (A hole lies
    /// in the sheet's material, clear of its cuts, so the part of it in the zone's region is on
    /// the zone's material: a piece that bends, or a tab.)
    fn reach(&self, c: Point2, r: f64, budget: &mut Budget) -> Result<Option<Reach>, HoleRefusal> {
        if clear_of_box(self.region_box, c, r) || !overlaps(self.region, c, r, budget)? {
            return Ok(None);
        }
        for (tab, panel) in self.tabs {
            if overlaps(tab, c, r, budget)? {
                return Ok(Some(Reach::Tab(*panel)));
            }
        }
        Ok(Some(Reach::Bends))
    }

    /// Whether the hole lies between the zone's ends, along the joint.
    fn holds_along(&self, c: Point2, r: f64) -> bool {
        let (a, _) = self.coords(c);
        a - r >= self.span.0 && a + r <= self.span.1
    }

    /// The hole of radius `r` round `c` that the bend runs through, `t` deep: its part in the
    /// zone as the bend maps it, and its parts on the `a` and `b` panels.
    fn bent_hole(
        &self,
        c: Point2,
        r: f64,
        t: f64,
        a: &FoldedPanel,
        b: &FoldedPanel,
    ) -> Result<HoleMass, HoleRefusal> {
        let (ca, cw) = self.coords(c);
        let (axis_point, axis) = self.bent.axis();
        let on_a = |p: Point2, depth: f64| Some((a.point(p, depth), 1.0));
        let on_b = |p: Point2, depth: f64| Some((b.point(p, depth), 1.0));
        let bend = |p: Point2, depth: f64| {
            let x = self.bent.point(p, depth)?;
            // The volume of the zone grows with the distance from the axis, against the neutral
            // radius its width wraps onto.
            let rho = (x - axis_point).cross(axis).length();
            Some((x, rho / self.neutral))
        };
        let parts: [(f64, f64, &PartMap); 3] = [
            (cw - r, 0.0, &on_a),
            (0.0, self.width, &bend),
            (self.width, cw + r, &on_b),
        ];
        // About the hole's middle, mid-depth, so that its moments keep their digits.
        let middle = parts
            .iter()
            .find(|(w0, w1, _)| cw >= *w0 && cw <= *w1)
            .and_then(|(_, _, map)| map(c, t / 2.0))
            .map(|(x, _)| x)
            .ok_or(HoleRefusal::Unreadable)?;
        let at = |a: f64, w: f64| c + self.along * (a - ca) + self.across * (w - cw);
        let mut sum = Sum::default();
        for (w0, w1, map) in parts {
            let (w0, w1) = (w0.max(cw - r), w1.min(cw + r));
            if w1 - w0 <= r * SLIVER {
                continue;
            }
            sum.part(map, &at, (ca, cw), r, t, (w0, w1), middle)
                .ok_or(HoleRefusal::Unreadable)?;
        }
        sum.hole(middle)
    }
}

/// Where a part of a hole takes a flat point and a depth: its point in space and the volume's
/// stretch there. `None` where the map cannot place the point.
type PartMap<'m> = dyn Fn(Point2, f64) -> Option<(Point3, f64)> + 'm;

/// The moments a hole's parts add up to: volume, its first and second moments about a point,
/// the area it opens in the body's two faces, and the area of its walls.
#[derive(Default)]
struct Sum {
    volume: f64,
    first: Vec3,
    second: Tensor3,
    faces: f64,
    walls: f64,
}

impl Sum {
    /// Adds the part of the hole of radius `r` round (`ca`, `cw`) (along and across the zone)
    /// that lies across from `w0` to `w1`, through the thickness `t`, as `map` takes the flat
    /// point `at(a, w)` and a depth into space and gives the volume's stretch there. Moments
    /// about `middle`. `None` where the map cannot place a point.
    #[allow(clippy::too_many_arguments)]
    fn part(
        &mut self,
        map: &PartMap,
        at: &dyn Fn(f64, f64) -> Point2,
        (ca, cw): (f64, f64),
        r: f64,
        t: f64,
        (w0, w1): (f64, f64),
        middle: Point3,
    ) -> Option<()> {
        // Across: w = cw + r sin θ, so the chord at w is 2 r cos θ and dw = r cos θ dθ.
        let angle = |w: f64| fmath::asin(((w - cw) / r).clamp(-1.0, 1.0));
        let (th0, th1) = (angle(w0), angle(w1));
        for (theta, weight) in panels(th0, th1) {
            let (sin, cos) = fmath::sin_cos(theta);
            let (w, half) = (cw + r * sin, r * cos);
            let dw = weight * r * cos;
            for (xa, wa) in GAUSS_3 {
                let a = ca + half * xa;
                let da = wa * half;
                let p = at(a, w);
                for (xd, wd) in GAUSS_3 {
                    let depth = t / 2.0 * (1.0 + xd);
                    let (x, stretch) = map(p, depth)?;
                    let dv = stretch * dw * da * wd * t / 2.0;
                    let d = x - middle;
                    self.volume += dv;
                    self.first += d * dv;
                    for (row, di) in self.second.iter_mut().zip([d.x, d.y, d.z]) {
                        for (cell, dj) in row.iter_mut().zip([d.x, d.y, d.z]) {
                            *cell += di * dj * dv;
                        }
                    }
                }
                // The faces it opens: the sheet's surface and the face a thickness in.
                for depth in [0.0, t] {
                    self.faces += map(p, depth)?.1 * dw * da;
                }
            }
        }
        // Its walls: round the hole's edge, where it lies across from w0 to w1, through the
        // thickness. A wall's way round the edge is stretched across by the volume's stretch,
        // and its way through the thickness is not.
        for (b0, b1) in [(th0, th1), (PI - th1, PI - th0)] {
            for (beta, weight) in panels(b0, b1) {
                let (sin, cos) = fmath::sin_cos(beta);
                let p = at(ca + r * cos, cw + r * sin);
                for (xd, wd) in GAUSS_8 {
                    let depth = t / 2.0 * (1.0 + xd);
                    let (_, stretch) = map(p, depth)?;
                    let run = stretch * cos;
                    self.walls += weight * r * (sin * sin + run * run).sqrt() * wd * t / 2.0;
                }
            }
        }
        Some(())
    }

    /// The hole these parts make, its moments taken about `middle`.
    fn hole(&self, middle: Point3) -> Result<HoleMass, HoleRefusal> {
        let v = self.volume;
        if !(v.is_finite() && v > 0.0) {
            return Err(HoleRefusal::NoVolume);
        }
        let shift = self.first / v;
        // Second moments about the centroid, then the inertia: tr(S) E - S.
        let s = [shift.x, shift.y, shift.z];
        let mut second = self.second;
        for (row, si) in second.iter_mut().zip(s) {
            for (cell, sj) in row.iter_mut().zip(s) {
                *cell -= v * si * sj;
            }
        }
        let [[s00, _, _], [_, s11, _], [_, _, s22]] = second;
        let trace = s00 + s11 + s22;
        let mut inertia = [[0.0; 3]; 3];
        for (i, (row, srow)) in inertia.iter_mut().zip(second).enumerate() {
            for (j, (cell, sij)) in row.iter_mut().zip(srow).enumerate() {
                *cell = if i == j { trace } else { 0.0 } - sij;
            }
        }
        Ok(HoleMass {
            volume: v,
            area: self.walls - self.faces,
            centroid: middle + shift,
            inertia,
        })
    }
}

/// The box of an outline's outer loop (its segments' hulls). `None` when a hull is not known.
fn outline_box(o: &Outline) -> Option<Extent2d> {
    o.outer()
        .iter()
        .map(Segment::bounds)
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .reduce(Extent2d::union)
}

/// Whether the disk of radius `r` round `c` keeps clear of the box `b`: its centre more than
/// `r` outside the box along x or along y. A region whose outline `b` holds then has no point
/// within `r` of `c` (its holes lie inside its outline), so [`overlaps`] says no too: this
/// answers sooner, without reading the region's curves. No box clears nothing.
fn clear_of_box(b: Option<Extent2d>, c: Point2, r: f64) -> bool {
    b.is_some_and(|b| !b.contains_point(c, r))
}

/// Whether the disk of radius `r` round `c` and `region` overlap. A loop of the region nearer
/// `c` than `r`, found on its curves, runs through the disk. Otherwise the disk lies on one side
/// of every loop, the side `c` is on, decided exactly. (Touching is not overlapping.)
fn overlaps(region: &Outline, c: Point2, r: f64, budget: &mut Budget) -> Result<bool, HoleRefusal> {
    for s in region.loops().flatten() {
        let (_, d) = nearest(s, c, budget).map_err(|_| HoleRefusal::Undecided)?;
        if d < r {
            return Ok(true);
        }
    }
    Ok(region_holds(region, c))
}

/// Whether `p` lies in `region`'s material: inside its outer loop and inside none of its holes,
/// decided exactly. A point a loop cannot be decided for (on it, within rounding) is held by
/// none.
fn region_holds(region: &Outline, p: Point2) -> bool {
    let holds = |l: &[Segment]| loop_holds(l, p) == Some(true);
    holds(region.outer()) && !region.holes().iter().any(|h| holds(h))
}

/// Composite Gauss-Legendre on [`PANELS`] equal panels from `a` to `b`: each node and its
/// weight.
fn panels(a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> {
    #[allow(clippy::cast_precision_loss)]
    let step = (b - a) / PANELS as f64;
    (0..PANELS).flat_map(move |k| {
        #[allow(clippy::cast_precision_loss)]
        let mid = a + step * (k as f64 + 0.5);
        GAUSS_8
            .into_iter()
            .map(move |(x, w)| (mid + step / 2.0 * x, w * step / 2.0))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A zone's box answers sooner only for a hole that keeps clear of the zone's region: on a
    /// stadium, whose arcs reach past their ends, no disk the box clears overlaps the region, and
    /// a disk past an arc's ends but within reach of its curve is not cleared (the pin's test).
    #[test]
    fn a_zones_box_clears_only_holes_clear_of_its_region() {
        let p = Point2::new;
        let stadium = Outline::of_segments(
            vec![
                Segment::Line {
                    start: p(0.0, -3.0),
                    end: p(10.0, -3.0),
                },
                Segment::Arc {
                    centre: p(10.0, 0.0),
                    start: p(10.0, -3.0),
                    end: p(10.0, 3.0),
                    sense: Sense::Forward,
                },
                Segment::Line {
                    start: p(10.0, 3.0),
                    end: p(0.0, 3.0),
                },
                Segment::Arc {
                    centre: p(0.0, 0.0),
                    start: p(0.0, 3.0),
                    end: p(0.0, -3.0),
                    sense: Sense::Forward,
                },
            ],
            Vec::new(),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let b = outline_box(&stadium);
        let mut budget = Budget::new(HOLE_WORK);
        let mut cleared = 0;
        for i in -16..=36 {
            for j in -16..=16 {
                let c = p(f64::from(i) * 0.5, f64::from(j) * 0.5);
                for r in [0.5, 2.0] {
                    if clear_of_box(b, c, r) {
                        cleared += 1;
                        assert!(
                            !overlaps(&stadium, c, r, &mut budget).unwrap_or(true),
                            "{c:?} {r}"
                        );
                    }
                }
            }
        }
        assert!(cleared > 0);
        // Past the right arc's ends (x = 10) but within 2 of its curve (x = 13).
        let c = p(14.5, 0.0);
        assert!(!clear_of_box(b, c, 2.0));
        assert_eq!(overlaps(&stadium, c, 2.0, &mut budget), Ok(true));
        assert!(clear_of_box(b, p(17.0, 0.0), 2.0));
    }
}
