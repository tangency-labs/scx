// Written for solidcorex. Apache-2.0.
//! Straight extrusions as the sweeps a kernel builds exact solids from (the pin's
//! `faceted_exchange::sweep`).
//!
//! An element that is one straight extrusion ([`ProfileExtrusion::is_straight`]) is a prism: its
//! profile, on the frame its placement gives, swept along that frame's normal ([`prism`]). Its
//! openings are sweeps too, gathered by the slab of space each runs through ([`slabs`]), so that
//! the openings of one slab can be cut as one tool. A circle with analytic source provenance
//! is that circle again, so a round hole is one cylinder, not a prism of many sides.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::SweepRefusal;
use crate::extrusion::ProfileExtrusion;
use crate::geometry::{Placement, signed_area};

/// How far (mm) the end of an opening may lie inside the extent of its host, along the way it is
/// swept, and still be where that extent ends. A file's last digits put it there: a recess that
/// starts 5 nm inside the face it opens from would leave a skin as thin over itself, or a cavity
/// no wider than the recess under it, and no interchange reader copes with either.
const FLUSH: f64 = 1e-3;

/// Points of a profile nearer than this (mm) are one point: files repeat a point with its last
/// digits changed, and a side that short is none a kernel sweeps.
const SAME_POINT: f64 = 1e-4;

/// The plane a placement puts a profile on: its origin, and its X and Y, unit and square. The
/// profile's point (u, v) lies at `origin + u·x + v·y`; the normal is `x × y`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// Point on the profile plane.
    pub origin: Point3,
    /// Unit direction of increasing profile X.
    pub x: Vec3,
    /// Unit direction of increasing profile Y.
    pub y: Vec3,
}

impl Frame {
    /// The frame of a placement: its origin, and its X and Y made unit and square. `None` when
    /// its axes span no plane or its origin is not a point.
    fn of(placement: &Placement) -> Option<Frame> {
        let unit = |v: Vec3| {
            let len = v.length();
            (len.is_finite() && len > 1e-9).then(|| v * (1.0 / len))
        };
        let z = unit(placement.z_axis)?;
        let across = placement.x_axis;
        let x = unit(across - z * across.dot(z))?;
        let origin = placement.origin;
        origin.is_finite().then(|| Frame {
            origin,
            x,
            y: z.cross(x),
        })
    }

    fn normal(&self) -> Vec3 {
        self.x.cross(self.y)
    }

    /// Where the point (u, v) of a profile on it lies.
    fn at(&self, &[u, v]: &[f64; 2]) -> Point3 {
        self.origin + self.x * u + self.y * v
    }
}

/// A closed ring of a profile.
#[derive(Clone, Debug, PartialEq)]
pub enum Ring {
    /// A whole circle, turning counter-clockwise or clockwise.
    Circle {
        /// Centre in the profile plane.
        centre: [f64; 2],
        /// Radius in millimetres.
        radius: f64,
        /// Positive orientation around the plane normal.
        counter_clockwise: bool,
    },
    /// A polygon: its corners in the order it runs round them, none repeating the one before.
    Polygon(Vec<[f64; 2]>),
}

/// A region of a profile: its outline, turning counter-clockwise, less its holes, which turn
/// clockwise.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    /// Counter-clockwise boundary.
    pub outer: Ring,
    /// Clockwise void boundaries.
    pub holes: Vec<Ring>,
}

/// Regions on a frame swept straight along its normal, from `start` to `end`: how far along it
/// from the frame's origin (mm).
#[derive(Clone, Debug, PartialEq)]
pub struct Sweep {
    /// Profile plane.
    pub frame: Frame,
    /// Lower signed sweep distance.
    pub start: f64,
    /// Upper signed sweep distance.
    pub end: f64,
    /// Profiles swept together.
    pub regions: Vec<Region>,
}

impl Sweep {
    /// An end of the sweep that lies less than [`FLUSH`] inside where `host` ends along it goes
    /// out past that end: the opening is meant to reach that face, and nothing of the host lies
    /// beyond it for the tool to take.
    fn reach_out(&mut self, host: &ProfileExtrusion<'_>) {
        let Some((low, high)) = extent(host, self.frame.origin, self.frame.normal()) else {
            return;
        };
        if self.start > low && self.start - low <= FLUSH {
            self.start = low - FLUSH;
        }
        if self.end < high && high - self.end <= FLUSH {
            self.end = high + FLUSH;
        }
    }
}

/// The signed span of a straight sweep along its frame's normal.
fn span(sense: Sense, depth: f64) -> (f64, f64) {
    match sense {
        Sense::Forward => (0.0, depth),
        Sense::Reversed => (-depth, 0.0),
    }
}

/// Whether ring `at` of an extrusion (the outline first) came from an analytic circle.
fn analytic(extrusion: &ProfileExtrusion<'_>, at: usize) -> bool {
    extrusion.analytic_rings.get(at).copied().unwrap_or(false)
}

/// A straight extrusion as a prism: its profile, on the frame its placement gives, swept along
/// that frame's normal (or against it, for one extruded downwards). `limit` is how far from the
/// origin (mm) a solid may reach.
///
/// # Errors
///
/// Why the extrusion is no prism ([`SweepRefusal`]).
pub fn prism(
    extrusion: &ProfileExtrusion<'_>,
    limit: f64,
    circle_samples: usize,
) -> Result<Sweep, SweepRefusal> {
    let sense = extrusion.is_straight().ok_or(SweepRefusal::Oblique)?;
    let depth = extrusion.depth_mm;
    if !(depth.is_finite() && depth > 1e-6) {
        return Err(SweepRefusal::NoDepth);
    }
    let frame = Frame::of(extrusion.placement).ok_or(SweepRefusal::InvalidFrame)?;
    let (start, end) = span(sense, depth);
    let normal = frame.normal();
    let reach = |p: &[f64; 2], along: f64| {
        (frame.at(p) + normal * along)
            .to_array()
            .iter()
            .all(|c| c.is_finite() && c.abs() <= limit)
    };
    if !extrusion
        .profile
        .iter()
        .all(|p| reach(p, start) && reach(p, end))
    {
        return Err(SweepRefusal::OutsideDesign);
    }
    let outer = ring(
        extrusion.profile,
        true,
        analytic(extrusion, 0),
        circle_samples,
    )
    .ok_or(SweepRefusal::EmptyProfile)?;
    let holes = extrusion
        .holes
        .iter()
        .enumerate()
        .filter_map(|(at, hole)| ring(hole, false, analytic(extrusion, at + 1), circle_samples))
        .collect();
    Ok(Sweep {
        frame,
        start,
        end,
        regions: vec![Region { outer, holes }],
    })
}

/// The openings of `host` by the slab of space each is swept through (between the same two
/// planes), in the order they come: a sweep for each slab, its regions the openings' profiles
/// on the frame of the first of them. An opening of no depth or no area is left out. Each
/// sweep's ends reach out past `host`'s faces they lie a hair inside ([`FLUSH`]).
///
/// # Errors
///
/// [`SweepRefusal::ObliqueOpening`] or [`SweepRefusal::InvalidOpeningFrame`] for the first
/// opening that is no straight sweep.
pub fn slabs<'a>(
    host: &ProfileExtrusion<'_>,
    openings: impl IntoIterator<Item = ProfileExtrusion<'a>>,
    circle_samples: usize,
) -> Result<Vec<Sweep>, SweepRefusal> {
    let mut slabs: Vec<Sweep> = Vec::new();
    for opening in openings {
        let sense = opening.is_straight().ok_or(SweepRefusal::ObliqueOpening)?;
        let depth = opening.depth_mm;
        if !(depth.is_finite() && depth > 1e-6) {
            continue;
        }
        let frame = Frame::of(opening.placement).ok_or(SweepRefusal::InvalidOpeningFrame)?;
        let (start, end) = span(sense, depth);
        let normal = frame.normal();
        // The slab it runs through, as one already found tells it: along that one's normal.
        let same = slabs.iter().position(|slab| {
            let across = slab.frame.normal();
            let turn = normal.dot(across);
            let level = (frame.origin - slab.frame.origin).dot(across);
            let (from, to) = if turn > 1.0 - 1e-9 {
                (level + start, level + end)
            } else if turn < -(1.0 - 1e-9) {
                (level - end, level - start)
            } else {
                return false;
            };
            (from - slab.start).abs() < 1e-6 && (to - slab.end).abs() < 1e-6
        });
        let at = same.unwrap_or_else(|| {
            slabs.push(Sweep {
                frame,
                start,
                end,
                regions: Vec::new(),
            });
            slabs.len() - 1
        });
        let Some(slab) = slabs.get_mut(at) else {
            continue;
        };
        // Its profile on the slab's frame.
        let onto = slab.frame;
        let place = |ring: &[[f64; 2]]| -> Vec<[f64; 2]> {
            ring.iter()
                .map(|p| {
                    let from = frame.at(p) - onto.origin;
                    [from.dot(onto.x), from.dot(onto.y)]
                })
                .collect()
        };
        let Some(outer) = ring(
            &place(opening.profile),
            true,
            analytic(&opening, 0),
            circle_samples,
        ) else {
            continue;
        };
        let holes = opening
            .holes
            .iter()
            .enumerate()
            .filter_map(|(at, hole)| {
                ring(
                    &place(hole),
                    false,
                    analytic(&opening, at + 1),
                    circle_samples,
                )
            })
            .collect();
        slab.regions.push(Region { outer, holes });
    }
    for slab in &mut slabs {
        slab.reach_out(host);
    }
    Ok(slabs)
}

/// The least and the most that a straight extrusion's solid reaches along the unit vector
/// `across`, measured from the point `from`: the levels of its corners.
fn extent(extrusion: &ProfileExtrusion<'_>, from: Point3, across: Vec3) -> Option<(f64, f64)> {
    let frame = Frame::of(extrusion.placement)?;
    let (start, end) = span(extrusion.is_straight()?, extrusion.depth_mm);
    let normal = frame.normal();
    let mut levels = extrusion.profile.iter().flat_map(|p| {
        let corner = frame.at(p) - from;
        [start, end].map(|along| (corner + normal * along).dot(across))
    });
    let first = levels.next()?;
    Some(levels.fold((first, first), |(low, high), level| {
        (low.min(level), high.max(level))
    }))
}

/// A closed polygon as a ring that turns counter-clockwise (or clockwise, for a hole), without
/// points that repeat the one before; `None` for one that encloses no area. Only a ring with
/// analytic source provenance may be reconstructed as a circle.
fn ring(
    points: &[[f64; 2]],
    counter_clockwise: bool,
    analytic: bool,
    circle_samples: usize,
) -> Option<Ring> {
    let apart = |a: &[f64; 2], b: &[f64; 2]| fmath::hypot(a[0] - b[0], a[1] - b[1]);
    let mut kept: Vec<[f64; 2]> = Vec::new();
    for p in points {
        if !(p[0].is_finite() && p[1].is_finite()) {
            return None;
        }
        if kept.last().is_none_or(|last| apart(last, p) > SAME_POINT) {
            kept.push(*p);
        }
    }
    // The last point joins the first: one that repeats it adds nothing.
    while kept.len() > 1
        && kept
            .first()
            .zip(kept.last())
            .is_some_and(|(a, b)| apart(a, b) <= SAME_POINT)
    {
        kept.pop();
    }
    if kept.len() < 3 {
        return None;
    }
    if let Some((centre, radius)) = analytic.then(|| circle_of(&kept, circle_samples)).flatten() {
        return Some(Ring::Circle {
            centre,
            radius,
            counter_clockwise,
        });
    }
    let area = signed_area(&kept);
    if !area.is_finite() || area.abs() <= 5e-10 {
        return None;
    }
    if (area > 0.0) != counter_clockwise {
        kept.reverse();
    }
    Some(Ring::Polygon(kept))
}

/// The circle a ring's points lie on, when they are that circle as the reader samples one
/// (the specified number of points, all as far from their middle and evenly spaced round it): its
/// centre and radius. This only validates a known analytic source; it does not infer provenance.
/// Sums run in the ring's order.
fn circle_of(points: &[[f64; 2]], circle_samples: usize) -> Option<([f64; 2], f64)> {
    let count = points.len();
    if count < 3 || count != circle_samples {
        return None;
    }
    let middle = points
        .iter()
        .fold([0.0, 0.0], |sum, p| [sum[0] + p[0], sum[1] + p[1]])
        .map(|c| c / count as f64);
    let from_middle = |p: &[f64; 2]| fmath::hypot(p[0] - middle[0], p[1] - middle[1]);
    let radius = points.iter().map(from_middle).sum::<f64>() / count as f64;
    if !(radius.is_finite() && radius > 1e-6) {
        return None;
    }
    let near = radius * 1e-6;
    let step = 2.0 * radius * fmath::sin(PI / count as f64);
    let round = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .all(|(p, next)| {
            (from_middle(p) - radius).abs() <= near
                && (fmath::hypot(next[0] - p[0], next[1] - p[1]) - step).abs() <= near
        });
    round.then_some((middle, radius))
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::TAU;

    #[test]
    fn a_matching_polygon_needs_analytic_provenance_to_become_a_circle() {
        let points: Vec<_> = (0..12)
            .map(|k| {
                let a = TAU * f64::from(k) / 12.;
                [14. + 2. * fmath::cos(a), 20. + 2. * fmath::sin(a)]
            })
            .collect();
        let placement = Placement::default();
        let literal = ProfileExtrusion {
            profile: &points,
            holes: &[],
            analytic_rings: &[],
            depth_mm: 6.,
            direction: -Vec3::Z,
            placement: &placement,
        };
        let sweep = prism(&literal, 100., 12).unwrap();
        assert_eq!((sweep.start, sweep.end), (-6., 0.));
        assert!(matches!(sweep.regions[0].outer, Ring::Polygon(_)));
        let analytic = ProfileExtrusion {
            analytic_rings: &[true],
            ..literal
        };
        let circle = &prism(&analytic, 100., 12).unwrap().regions[0].outer;
        assert!(matches!(
            circle,
            Ring::Circle { centre, radius, .. }
                if (*radius - 2.).abs() < 1e-12
                    && (centre[0] - 14.).abs() < 1e-12
                    && (centre[1] - 20.).abs() < 1e-12
        ));
        // Eleven samples of a twelve-sided circle are no circle the reader made.
        assert!(matches!(
            prism(&analytic, 100., 11).unwrap().regions[0].outer,
            Ring::Polygon(_)
        ));
        let oblique = ProfileExtrusion {
            direction: Vec3::new(1., 0., 1.),
            ..analytic
        };
        assert_eq!(prism(&oblique, 100., 12), Err(SweepRefusal::Oblique));
        // Its corners reach 22 from the origin: outside a limit of 20.
        assert_eq!(prism(&literal, 20., 12), Err(SweepRefusal::OutsideDesign));
    }

    #[test]
    fn a_small_hole_in_map_coordinates_is_kept() {
        let (east, north) = (450_000_000., 5_500_000_000.);
        let square = |from: f64, to: f64| {
            [[from, from], [to, from], [to, to], [from, to]].map(|[x, y]| [east + x, north + y])
        };
        let hole = square(95., 105.).to_vec();
        let placement = Placement {
            origin: Point3::new(-east, -north, 0.),
            ..Placement::default()
        };
        let plate = ProfileExtrusion {
            profile: &square(0., 200.),
            holes: std::slice::from_ref(&hole),
            analytic_rings: &[],
            depth_mm: 8.,
            direction: Vec3::Z,
            placement: &placement,
        };
        let clockwise: Vec<_> = hole.iter().rev().copied().collect();
        assert_eq!(
            prism(&plate, 1000., 36).unwrap().regions[0].holes,
            [Ring::Polygon(clockwise)]
        );
    }

    #[test]
    fn opposed_openings_on_the_same_slab_keep_their_placed_regions() {
        let placement = Placement::default();
        let ring = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let host = ProfileExtrusion {
            profile: &ring,
            holes: &[],
            analytic_rings: &[],
            depth_mm: 10.,
            direction: Vec3::Z,
            placement: &placement,
        };
        // Swept down from z = 10: the same slab, its Y turned to -Y, so (1, 1) lands at
        // (6, -1) on the first opening's frame.
        let reverse = Placement {
            origin: Point3::new(5., 0., 10.),
            z_axis: -Vec3::Z,
            ..placement.clone()
        };
        let openings = slabs(
            &host,
            [
                host,
                ProfileExtrusion {
                    placement: &reverse,
                    ..host
                },
            ],
            36,
        )
        .unwrap();
        assert_eq!(openings.len(), 1);
        assert_eq!(openings[0].regions.len(), 2);
        assert_eq!((openings[0].start, openings[0].end), (0., 10.));
        assert!(
            matches!(&openings[0].regions[1].outer, Ring::Polygon(p) if p.contains(&[6., -1.]))
        );
    }

    #[test]
    fn an_opening_a_hair_inside_its_host_reaches_out_past_the_face() {
        let placement = Placement::default();
        let square = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let host = ProfileExtrusion {
            profile: &square,
            holes: &[],
            analytic_rings: &[],
            depth_mm: 10.,
            direction: Vec3::Z,
            placement: &placement,
        };
        let inside = Placement {
            origin: Point3::new(0., 0., 5e-4),
            ..placement.clone()
        };
        let recess = ProfileExtrusion {
            depth_mm: 5.,
            placement: &inside,
            ..host
        };
        let found = slabs(&host, [recess], 36).unwrap();
        // It starts 0.5 µm inside the bottom face (within FLUSH), so it reaches 1 µm below it.
        assert_eq!((found[0].start, found[0].end), (-5e-4 - FLUSH, 5.));
    }
}
