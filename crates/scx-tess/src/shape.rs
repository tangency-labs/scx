// Written for solidcorex. Apache-2.0.
//! Shaping a face to a smallest angle ([`crate::TessSpec::with_min_angle`], the pin's
//! `MeshSpec` and the Delaunay refinement on the surface of its `shape`), run by
//! [`crate::curved::refine`] once every triangle holds the face's chord bound in `uv`.
//!
//! **One mesh, a queue (the pin's `shape`).** The face's triangulation held to the chord is
//! first made Delaunay in space by flips ([`Mesh::flip`], the pin's `Mesh::flip`: a side whose
//! two opposite corners' angles in space add up past half a turn is flipped, where both new
//! triangles keep their turn in the scaled `uv`). Then every triangle goes through a queue,
//! once and again whenever it changes: one sharper than the angle in space (not on a pole and
//! not sharpest at a corner between two boundary segments, which keeps its angle), or one whose
//! chord bound fails (the pin's `sags` and `long`: scx's bound is the face's proved one, which
//! holds the size field too), gets a point at its circumcentre in space, carried to the scaled
//! `uv` by the triangle's own affine map. The point is put in place ([`Mesh::insert`], three
//! triangles in one, or four in two on a side) and the sides facing it flipped in space, at most
//! [`FLIPS_PER_POINT`]; what the insert and its flips made goes back on the queue. A face is
//! never triangulated again while it is shaped.
//!
//! **Held back.** A point nearer a corner around it than [`CROWDED`] of the triangle's longest
//! side in space (the pin's rule, held against the corners of the triangle it lands in and of
//! its neighbours) is not added, and that triangle is not tried again. A point inside a boundary
//! segment's diametral ball, or past a segment from the triangle (the walk to it stops there,
//! outside the face), is not added: the segment is cut instead (Ruppert's rule). A boundary
//! segment is an edge's, shared with the face across it, so the cut is not made here: it is
//! asked of the caller, which cuts the edge at the segment's middle parameter and meshes every
//! face again ([`crate::face`]). A triangle whose chord fails on a boundary side alone has that
//! side cut too (as [`crate::curved::refine`] does).
//!
//! **Pole caps.** A ring side of a pole's cap ([`crate::cap`]) is no edge's: a point that
//! would fall in its lens halves it in the face where the halves of its fan's angle at the pole
//! still keep the angle, at most [`MOST_RING_SPLITS`] times (the pin's `split_ring`), else is
//! moved to the side's off-centre (the pin's `off_centre`, Üngör): the point on its bisector
//! toward the face from which it is seen at half a turn less twice the angle, so the triangle on
//! it keeps the angle at both ends. The caps' fans are never flipped or refined.
//!
//! **Creases.** A side of a crease line laid in the face ([`crate::grid`]) is no edge's either:
//! a point that would cut one has it halved in the face, on the crease, by the same
//! [`SHORTEST`] rule as an edge's segment, never asked of the edges.
//!
//! **Held to the chord** ([`Shaping::held`], PF11286). A flip may break the chord two triangles
//! hold; a point put into what it made mends that, and most faces reach their angle through such
//! states. Where a face is thinner than its triangles are long (a slender cone's point, a narrow
//! bump), the flips join its two sheets, and the points that part them are flipped together again
//! without end. The sign of it is in the triangles that miss the chord: the face's normals at two
//! corners stand at a right angle or more. A point put in for one such parts them, or the next is
//! put in beside it for a shorter one, and so on down to the chord, for which the first ones'
//! length gives a scale ([`most_descent`]). A longer descent is taken for the flips' own doing: it
//! ends ([`Shaped::Joins`]), and the caller has the face shaped again from its start, held: no
//! flip and no point for an angle breaks a chord that holds, no point for an angle lies nearer
//! a corner than the triangle's shortest side, and no segment under `sqrt(2)` of that is cut
//! for one. That keeps the points for an angle from crowding where it is out of reach. It
//! bounds nothing by itself: half of such a segment may be shorter than that side, a cap's ring
//! side is halved by its own rule, and points for the chord go in as ever. What ends a held
//! face is what ends any (**Ending**).
//!
//! **Ending.** Every loop is bounded: the points added ([`MOST_POINTS`] a face, the pin's
//! `MAX_MESH_REFINE`, named [`ShapeLimit::Points`]), the flips of the first pass
//! ([`FLIPS_PER_TRIANGLE`] a triangle) and after each point ([`FLIPS_PER_POINT`]), the steps of
//! each walk ([`WALK_STEPS`]), and a unit of the budget for every triangle taken from the queue,
//! every step walked and every flip, made or, on a face held to the chord, tried and turned down.
//! The caller's stop is read every [`STOP_EVERY`] triangles taken and sides looked at. What is
//! left sharper is named, never hidden ([`crate::PlanStats::unshaped`]). A triangle left
//! failing the chord (its point held back, or the points spent) is not left in the mesh: the
//! face is the triangulation it started from, held to the chord, named unshaped
//! ([`Shaped::Short`]), where the pin would leave the triangle off the surface by more than the
//! chord.

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
use std::collections::{BTreeSet, VecDeque};
use std::hash::BuildHasherDefault;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::domain::ParamDomain;
use scx_num::fmath::{atan2, tan};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::cdt::CdtError;
use crate::chart::Chart;
use crate::curved::{Points, Read, Reader, Split, corners};
use crate::stats::ShapeLimit;

/// The most points shaping adds to a face, less the points it has already (the pin's
/// `MAX_MESH_REFINE`, less the points its refinement for the sag added).
pub(crate) const MOST_POINTS: usize = 200_000;

/// The flips per triangle the first pass of [`Mesh::flip`] may make (the pin's
/// `FLIPS_PER_TRIANGLE`).
const FLIPS_PER_TRIANGLE: usize = 8;

/// The flips the pass after one new point may make (the pin's `FLIPS_PER_POINT`).
const FLIPS_PER_POINT: usize = 256;

/// The steps of the walk to a new point; past them it is lost and not added (the pin's
/// `WALK_STEPS`).
const WALK_STEPS: usize = 4096;

/// How far, as a share of a triangle's longest side in the scaled `uv`, a point may lie past
/// one of its sides and still be on it, for the walk (the pin's `locate`).
const ON_SIDE: f64 = 1e-12;

/// The most times a pole cap's ring side is halved from a side of the ring as made (the pin's
/// `MAX_RING_SPLITS`).
pub(crate) const MOST_RING_SPLITS: u8 = 2;

/// How much wider than the angle an off-centre's triangle is planned (the pin's), so rounding
/// leaves it no sharper.
const OFF_CENTRE_MARGIN: f64 = 1e-3;

/// How far past half a turn the corners facing a side must see it to flip it (the pin's): sides
/// of cocircular corners stay.
const FLIP_MARGIN: f64 = 1e-12;

/// A point is not added nearer a corner around it, in space, than this fraction of the longest
/// side of the triangle it is for (the pin's `CROWDED`): the circumcentre of a triangle that is
/// Delaunay in space is at least half that side from every corner, and one nearer is not its
/// circumcentre (a flip its `uv` turn forbade), which added would make a sliver, as the next
/// point would.
pub(crate) const CROWDED: f64 = 0.25;

/// The least area of a triangle shaping refines, as the side of a square in shares of the
/// chord (the pin's `floor` in `shape`: `(1e-3 tol)^2`).
const FLOOR: f64 = 1e-3;

/// The most steps the circumcentre's projection onto the surface takes (the pin's `newton`).
const PROJECT_STEPS: usize = 60;

/// A boundary segment no longer than this many resolution zones in space is not cut: its
/// halves would be too short to tell apart.
pub(crate) const SHORTEST: f64 = 4.0;

/// What shaping a face reads: the angle, the scale of the `uv` it is triangulated in, the
/// resolution zone, the spec's chord (the narrow rule's, the pin's `tol`) and the surface.
pub(crate) struct Shaping<'a> {
    pub(crate) min: f64,
    pub(crate) chart: &'a Chart,
    pub(crate) zone: f64,
    pub(crate) chord: f64,
    pub(crate) surface: &'a Surface,
    /// Whether what is done for an angle may not break a chord that holds (the module's **Held
    /// to the chord**).
    pub(crate) held: bool,
    /// The grid [`foot`] searches from where the guess misses, made on first use: one face's
    /// surface only.
    pub(crate) starts: Starts,
}

/// The grid of surface points [`foot`] searches from where Gauss-Newton from the guess ends
/// beyond the reach (the pin's `Starts`): each start's point and parameters, at most
/// [`MAX_STARTS`], the same for every point of one surface, evaluated once on first use.
#[derive(Default)]
pub(crate) struct Starts(std::cell::OnceCell<Vec<(Point3, Point2)>>);

impl Starts {
    /// Whether the search ran on the face, found or not: it makes the grid before its first
    /// start. The mark of the Sample site `uv_grid_start` ([`Owed::UvGridStart`](scx_num::cert::Owed::UvGridStart)).
    pub(crate) fn searched(&self) -> bool {
        self.0.get().is_some()
    }
}

/// Evenly spaced starts along each direction of the grid (the pin's `EVEN_STARTS`).
const EVEN_STARTS: usize = 16;
/// Starts inside each knot span of a direction where the surface has its own knots (the
/// pin's `SPAN_STARTS`).
const SPAN_STARTS: usize = 2;
/// The most points of the surface the grid holds (the pin's `MAX_STARTS`).
const MAX_STARTS: usize = 1 << 14;
/// The most of them Gauss-Newton is run from, the nearest first (the pin's `NEWTON_STARTS`).
const NEWTON_STARTS: usize = 32;

/// How shaping a face ended.
#[derive(Debug)]
pub(crate) enum Shaped {
    /// Every triangle holds the chord, shaped as far as the limits let it: the triangles, their
    /// worst bound and those that lean.
    Done {
        tris: Vec<[u32; 3]>,
        worst: f64,
        leaning: Vec<[u32; 3]>,
    },
    /// A triangle was left failing the chord: the face keeps the triangulation shaping started
    /// from. The points shaping added stay in the face's points, on no triangle.
    Short,
    /// Not held, its points for triangles that join two sheets of the face descend from one
    /// another further than such triangles can shrink: the flips make them again. To be shaped
    /// again from its start, held.
    Joins,
}

/// Why shaping stopped short of an answer.
#[derive(Debug, PartialEq)]
pub(crate) enum Halt {
    /// The triangulation's fault or the budget's end.
    Cdt(CdtError),
    /// The caller stopped it.
    Stopped,
}

impl From<CdtError> for Halt {
    fn from(e: CdtError) -> Self {
        Self::Cdt(e)
    }
}

impl From<Exhausted> for Halt {
    fn from(e: Exhausted) -> Self {
        Self::Cdt(e.into())
    }
}

impl From<Stopped> for Halt {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// How often the caller's stop is checked: every this many triangles taken from the queue, and
/// every this many sides [`Mesh::flip`] looks at.
const STOP_EVERY: u32 = 1024;

/// Shapes the triangles `tris` of `s` (held to the chord in the scaled `uv`, the caps' fans
/// among them) to the angle `sh.min` in space, adding points to `s` (the pin's `shape`): see
/// the module. `read` reads a triangle's chord bound as [`crate::curved::refine`] does.
///
/// # Errors
///
/// [`CdtError::Lost`] for an index out of range, [`CdtError::Exhausted`] when the budget runs
/// out, [`Halt::Stopped`] when the caller stops it.
#[allow(clippy::too_many_lines)]
pub(crate) fn shape(
    s: &mut Points,
    tris: &[[u32; 3]],
    sh: &Shaping<'_>,
    read: &Reader<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Shaped, Halt> {
    stop.check()?;
    let min = sh.min;
    let mut fans = s.fans.clone();
    fans.sort_unstable();
    let mut m = Mesh::new(s, tris, |t| fans.binary_search(&t).is_ok())?;
    if sh.held {
        m.twin = Some(twins(s));
    }
    // For each point put in for a triangle that joins two sheets, how far it descends from others
    // put in so, and the longest side of the triangles they were for; zeros for any other point
    // (past the end too).
    // perf: the corners' normals of each triangle that fails the chord, on a face not held to it.
    let mut descent: Vec<(u32, f64)> = Vec::new();
    // The surface's Delaunay triangulation of the points the `uv` one was made of.
    let mut all: Vec<(u32, u32)> = m
        .sides
        .iter()
        .filter(|(_, ts)| ts[1] != NONE && **ts != MANY)
        .map(|(e, _)| *e)
        .collect();
    all.sort_unstable();
    let first = FLIPS_PER_TRIANGLE.saturating_mul(m.tris.len().max(1));
    let mut boundary = None;
    m.flip(s, all, first, (read, &mut boundary), budget, stop)?;
    let floor = if sh.chord.is_finite() && sh.chord > 0.0 {
        let least = FLOOR * sh.chord;
        least * least
    } else {
        0.0
    };
    let most = MOST_POINTS.saturating_sub(s.uv.len());
    let mut added = 0usize;
    let mut edge_sides = None;
    // The triangles (their corners, sorted) given up on for a point crowded or a ring side they
    // may not split: they stay given up whatever changes round them (the pin's `dead`).
    let mut dead: BTreeSet<[u32; 3]> = BTreeSet::new();
    let sorted = |mut t: [u32; 3]| {
        t.sort_unstable();
        t
    };
    let mut queue: VecDeque<u32> = (0..m.tris.len())
        .filter_map(|t| u32::try_from(t).ok())
        .collect();
    let mut taken = 0u32;
    while let Some(ti) = queue.pop_front() {
        budget.charge(1)?;
        taken = taken.wrapping_add(1);
        if taken.is_multiple_of(STOP_EVERY) {
            stop.check()?;
        }
        let Some(&t) = m.tris.get(ti as usize) else {
            continue;
        };
        if m.is_stuck(ti) || m.is_frozen(ti) || collapsed(s, t) || dead.contains(&sorted(t)) {
            continue;
        }
        let reading = m.reading(ti, s, read, &mut boundary)?;
        let fails = !matches!(reading, Read::Holds(_));
        let angle = answerable(s, t, sh.zone, &|e| m.kept(e)).ok_or(CdtError::Lost)?;
        let sharp = angle < min;
        if !(sharp || fails) {
            continue;
        }
        if let Read::Cut(ks) = reading {
            // A boundary side that fails alone holds the triangle out whatever is put inside
            // it: it is cut instead (as `refine` asks it).
            for ends in ks {
                let split = Split { ends, at: 0.5 };
                if !s.splits.contains(&split) {
                    s.splits.push(split);
                }
            }
            if !s.cut_folds {
                s.limit(ShapeLimit::Rounds);
            }
            m.give_up(ti);
            continue;
        }
        let [a, b, c] = t.map(|i| s.xy.get(i as usize).copied());
        let [pa, pb, pc] = t.map(|i| s.at.get(i as usize).copied());
        let (Some(a), Some(b), Some(c), Some(pa), Some(pb), Some(pc)) = (a, b, c, pa, pb, pc)
        else {
            return Err(CdtError::Lost.into());
        };
        // A triangle of no more area than the floor is left as it is (the pin's `floor` in
        // `shape`): finer than the chord resolves anything, so a point in it or a cut beside
        // it only halves toward it.
        let area = 0.5 * (pb - pa).cross(pc - pa).length();
        if area.is_nan() || area <= floor {
            if sharp {
                s.limit(ShapeLimit::Floor);
            }
            m.give_up(ti);
            continue;
        }
        if added >= most {
            s.limit(ShapeLimit::Points);
            break;
        }
        let Some((plain, _)) = circle(a, b, c) else {
            if sharp {
                s.limit(ShapeLimit::Floor);
            }
            m.give_up(ti);
            continue;
        };
        // The circumcentre in space, carried to `uv` by the triangle's own map (the pin's): the
        // triangles are Delaunay in space, so it is the point that removes the triangle. The
        // circle's centre in `uv` only for a triangle with none in space.
        let weights = circumcentre([pa, pb, pc]);
        let mut cc = weights.map_or(plain, |[wa, wb, wc]| {
            Point2::new(
                wa * a.x + wb * b.x + wc * c.x,
                wa * a.y + wb * b.y + wc * c.y,
            )
        });
        let longest = (pb - pa)
            .length()
            .max((pc - pb).length())
            .max((pa - pc).length());
        let shortest = (pb - pa)
            .length()
            .min((pc - pb).length())
            .min((pa - pc).length());
        // The circumradius of a triangle sharper than the angle (30 degrees at most,
        // [`crate::MAX_MESH_MIN_ANGLE`]) is over its shortest side, and the triangles are
        // Delaunay, so no corner lies nearer its circumcentre than that. A point nearer one is
        // not its circumcentre: where the face is thinner than the triangle is long the closest
        // point of the surface is on the sheet across, or a flip was held back.
        let crowd = if fails || !sh.held {
            CROWDED * longest
        } else {
            shortest.max(CROWDED * longest)
        };
        let unscaled = |q: Point2| sh.chart.uv(q);
        // The circumcentre is in the triangle's plane, off the surface, and the affine guess in
        // `uv` carries it a long way past the triangle where the triangle is thin: its closest
        // point on the surface is the point to add (the pin's `project`, from the affine guess,
        // accepted within the circumradius and the chord). A plane is its own plane.
        // perf: a Newton projection per point added on every face but a plane, up to PROJECT_STEPS
        // steps of a jet each (PF1101 min-angle-3: fuselage +17% op, bar-top fillet +37%).
        if let Some([_, wb, wc]) = weights
            && !matches!(sh.surface, Surface::Plane(_))
        {
            let centre = pa + (pb - pa) * wb + (pc - pa) * wc;
            let reach = (centre - pa).length() + sh.chord;
            let Some(q) = foot(sh, centre, unscaled(cc), reach, budget)? else {
                m.give_up(ti);
                continue;
            };
            cc = sh.chart.xy(q);
        }
        let mut located = m.locate(s, ti, cc, budget)?;
        let mut at = match located {
            Located::Inside(_) | Located::OnSide(..) => Some(sh.surface.point(unscaled(cc))),
            Located::Beyond(..) | Located::Lost => None,
        };
        let mut near = encroaches(&m, s, located, at, min)?;
        if !near.is_empty() && near.iter().all(|e| ring_depth(s, *e).is_some()) {
            // Only ring sides: the first is halved in the face, where its fan's halves keep
            // the angle; otherwise the point is moved to the side's off-centre, which lies on
            // the edge of its lens and so encroaches on nothing it is for.
            let e = near.first().copied().ok_or(CdtError::Lost)?;
            let depth = ring_depth(s, e).ok_or(CdtError::Lost)?;
            if added < most
                && halves(s, [e.0, e.1], depth, min).ok_or(CdtError::Lost)?
                && let Some((made, facing)) = m.split_ring(s, e, sh, CROWDED * longest)?
            {
                added += 1;
                let flipped = m.flip(
                    s,
                    facing,
                    FLIPS_PER_POINT,
                    (read, &mut boundary),
                    budget,
                    stop,
                )?;
                queue.extend(made);
                queue.extend(flipped);
                queue.push_back(ti);
                continue;
            }
            let moved = match off_centre(&m, s, e, min)? {
                Some((from, q)) => {
                    let to = m.locate(s, from, q, budget)?;
                    let p = match to {
                        Located::Inside(_) | Located::OnSide(..) => {
                            Some(sh.surface.point(unscaled(q)))
                        }
                        Located::Beyond(..) | Located::Lost => None,
                    };
                    (p.is_some() && encroaches(&m, s, to, p, min)?.is_empty()).then_some((to, q, p))
                }
                None => None,
            };
            let Some((to, q, p)) = moved else {
                dead.insert(sorted(t));
                s.limit(ShapeLimit::SidesOnNoEdge);
                m.give_up(ti);
                continue;
            };
            (located, cc, at) = (to, q, p);
            near.clear();
        }
        if sh.held && !near.is_empty() && !fails {
            // A point in a side's diametral ball lies within `1/sqrt(2)` of the side's length of
            // one of its ends: a side shorter than `sqrt(2)` of the triangle's shortest has no
            // circumcentre in its ball, by the same reading, and is not cut for this one.
            let mut kept = Vec::with_capacity(near.len());
            for &(i, j) in &near {
                if ring_depth(s, (i, j)).is_some() || side_length(s, i, j)? >= SQRT_2 * shortest {
                    kept.push((i, j));
                }
            }
            if kept.is_empty() {
                dead.insert(sorted(t));
                s.limit(ShapeLimit::Crowded);
                m.give_up(ti);
                continue;
            }
            near = kept;
        }
        if !near.is_empty() {
            let narrow = narrower_than([pa, pb, pc], sh.chord)
                && edge_sides
                    .get_or_insert_with(|| EdgeSides::of(s))
                    .sliver(t, &s.at, sh.chord);
            let mut halved = None;
            for &(i, j) in &near {
                if ring_depth(s, (i, j)).is_some() {
                    // A ring side beside a segment: the segment is dealt with, the ring kept.
                    continue;
                }
                if s.creases.iter().any(|c| *c == [i, j] || *c == [j, i]) {
                    // A crease's side is no edge's: halved in the face.
                    if !long_enough(s, i, j, sh.zone)? {
                        s.limit(ShapeLimit::Narrow);
                    } else if halved.is_none() && added < most {
                        halved = m.halve(s, (i, j), sh)?;
                    }
                } else if narrow {
                    // Narrower than the chord: not cut (the pin's narrow rule).
                    s.limit(ShapeLimit::Narrow);
                } else {
                    match cuttable(s, i, j, sh.zone) {
                        Some(ends) => {
                            if !s.cut_folds {
                                // Asked past the cut rounds: the rounds do not cut it.
                                s.limit(ShapeLimit::Rounds);
                            }
                            let split = Split { ends, at: 0.5 };
                            if !s.splits.contains(&split) {
                                s.splits.push(split);
                            }
                        }
                        None if !long_enough(s, i, j, sh.zone)? || unresolved(s, i, j) => {
                            s.limit(ShapeLimit::Narrow);
                        }
                        None => s.limit(ShapeLimit::SidesOnNoEdge),
                    }
                }
            }
            if let Some((made, facing)) = halved {
                added += 1;
                let flipped = m.flip(
                    s,
                    facing,
                    FLIPS_PER_POINT,
                    (read, &mut boundary),
                    budget,
                    stop,
                )?;
                queue.extend(made);
                queue.extend(flipped);
                queue.push_back(ti);
            } else {
                m.give_up(ti);
            }
            continue;
        }
        let Some(mut at) = at else {
            m.give_up(ti);
            continue;
        };
        // Not a sliver's worth from a corner of the triangle it lands in or of its neighbours.
        let landed = match located {
            Located::Inside(tj) | Located::OnSide(tj, ..) => tj,
            Located::Beyond(..) | Located::Lost => {
                m.give_up(ti);
                continue;
            }
        };
        if m.crowds(s, landed, at, crowd)? {
            // A triangle that fails the chord is not left failing for its circumcentre's
            // crowding (the face would go back to its unshaped triangulation): its middle is
            // put in instead, as refinement puts it, where that crowds and encroaches on
            // nothing (PF2851 on the 61-section fuselage at chord 2).
            let inside = if fails {
                middle_point(&m, s, sh, ti, [a, b, c], CROWDED * longest, min, budget)?
            } else {
                None
            };
            let Some((to, q, p)) = inside else {
                dead.insert(sorted(t));
                s.limit(ShapeLimit::Crowded);
                m.give_up(ti);
                continue;
            };
            (located, cc, at) = (to, q, p);
        }
        let n = u32::try_from(s.uv.len()).map_err(|_| CdtError::Lost)?;
        if fails && !sh.held && joins(s, sh.surface, t).ok_or(CdtError::Lost)? {
            let from = t.iter().filter_map(|&k| descent.get(k as usize));
            let (depth, longest) = from.fold((0, longest), |(d, l), &(e, m)| (d.max(e), l.max(m)));
            let depth = depth + 1;
            if depth > most_descent(longest, sh.chord) {
                return Ok(Shaped::Joins);
            }
            descent.resize(s.uv.len(), (0, 0.0));
            descent.push((depth, longest));
        }
        s.push(unscaled(cc), at, None, false);
        s.xy.push(cc);
        let reads = if sh.held {
            m.parts_read(s, located, n, read, &mut boundary)?
        } else {
            Vec::new()
        };
        let breaks = !fails && !reads.iter().all(|r| matches!(r, Read::Holds(_)));
        let put = if breaks {
            dead.insert(sorted(t));
            s.limit(ShapeLimit::Crowded);
            None
        } else {
            m.insert(located, n, false)?
        };
        let Some((made, facing)) = put else {
            s.pop();
            s.xy.pop();
            descent.truncate(s.uv.len());
            m.give_up(ti);
            continue;
        };
        for (&ti, r) in made.iter().zip(reads) {
            if let Some(slot) = m.read.get_mut(ti as usize) {
                *slot = Some(r);
            }
        }
        added += 1;
        let flipped = m.flip(
            s,
            facing,
            FLIPS_PER_POINT,
            (read, &mut boundary),
            budget,
            stop,
        )?;
        queue.extend(made);
        queue.extend(flipped);
    }
    // Every triangle read: the worst bound and the leaning ones, or short where one fails.
    let mut worst = 0.0f64;
    let mut leaning = Vec::new();
    for ti in 0..m.tris.len() {
        let ti = u32::try_from(ti).map_err(|_| CdtError::Lost)?;
        let t = *m.tris.get(ti as usize).ok_or(CdtError::Lost)?;
        match m.reading(ti, s, read, &mut boundary)? {
            Read::Holds(h) => {
                worst = worst.max(h.sag);
                if h.leans {
                    leaning.push(t);
                }
            }
            Read::Cut(_) | Read::Fails => return Ok(Shaped::Short),
        }
    }
    Ok(Shaped::Done {
        tris: m.tris,
        worst,
        leaning,
    })
}

/// The face's normals at the corners of `t`, `None` at one without (a pole's). The outer `None`
/// for an index out of range.
fn normals(s: &Points, surface: &Surface, t: [u32; 3]) -> Option<[Option<Vec3>; 3]> {
    let mut out = [None; 3];
    for (n, k) in out.iter_mut().zip(t) {
        let uv = *s.uv.get(k as usize)?;
        *n = surface.normal(uv, [Approach::Above; 2]).map(Vec3::from);
    }
    Some(out)
}

/// Whether the face's normals at two corners of `t` stand at a right angle or more: a triangle
/// from one sheet of a thin face to the other. `None` for an index out of range.
fn joins(s: &Points, surface: &Surface, t: [u32; 3]) -> Option<bool> {
    let [a, b, c] = normals(s, surface, t)?;
    let apart = |p: Option<Vec3>, q: Option<Vec3>| p.zip(q).is_some_and(|(p, q)| p.dot(q) <= 0.0);
    Some(apart(a, b) || apart(b, c) || apart(c, a))
}

/// The most points put in one beside another for ever shorter triangles that join two sheets of
/// the face and miss the chord, where the longest of them has a side `longest`, before the face is
/// shaped held instead. A scale, not a bound: after `j` bisections of its longest side a
/// triangle's diameter is at most `sqrt(3) 2^(-j/2)` of the first one's (Stynes 1980), and this is
/// the `j` that brings it under two chords, the side over which a half circle sags the chord.
/// Points are not put in at the middles of sides, and a triangle of shorter sides can join two
/// sheets and miss the chord (under a narrow parabola's top the sag has no such share of the
/// side). A face taken for one whose flips never settle that would have reached its angle comes
/// out held, maybe sharper and then named; its chord is checked all the same.
fn most_descent(longest: f64, chord: f64) -> u32 {
    let least = 2.0 * chord;
    let mut diameter = sqrt(3.0) * longest;
    let mut points = 0;
    while least > 0.0 && diameter >= least && diameter.is_finite() {
        diameter *= FRAC_1_SQRT_2;
        points += 1;
    }
    points
}

/// The length in space of the side `i j`.
fn side_length(s: &Points, i: u32, j: u32) -> Result<f64, CdtError> {
    let at = |k: u32| s.at.get(k as usize).copied().ok_or(CdtError::Lost);
    Ok((at(j)? - at(i)?).length())
}

/// The middle (in the scaled `uv`) of the triangle `ti` with corners `xy`, located, with its
/// point on the surface: `None` where it lands outside the triangulation, encroaches on a kept
/// side, or lies within `crowd` of a corner around it.
#[allow(clippy::too_many_arguments)]
fn middle_point(
    m: &Mesh,
    s: &Points,
    sh: &Shaping<'_>,
    ti: u32,
    xy: [Point2; 3],
    crowd: f64,
    min: f64,
    budget: &mut Budget,
) -> Result<Option<(Located, Point2, Point3)>, Halt> {
    let [a, b, c] = xy;
    let q = Point2::new((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0);
    let to = m.locate(s, ti, q, budget)?;
    let landed = match to {
        Located::Inside(tj) | Located::OnSide(tj, ..) => tj,
        Located::Beyond(..) | Located::Lost => return Ok(None),
    };
    let p = sh.surface.point(sh.chart.uv(q));
    if !encroaches(m, s, to, Some(p), min)?.is_empty() || m.crowds(s, landed, p, crowd)? {
        return Ok(None);
    }
    Ok(Some((to, q, p)))
}

/// Where a point lies in the face's triangulation (the pin's `Located`).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Located {
    /// Inside the triangle.
    Inside(u32),
    /// On the side `a b` of the triangle, `a b` in its turn.
    OnSide(u32, u32, u32),
    /// Past the kept or outer side `a b`.
    Beyond(u32, u32),
    /// Not found within [`WALK_STEPS`].
    Lost,
}

/// A side as its two ends, the smaller first.
fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// The triangle `t` turned to start at its corner `k`.
fn turn(t: [u32; 3], k: usize) -> [u32; 3] {
    let [a, b, c] = t;
    match k % 3 {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    }
}

/// Whether two of `t`'s corners are one point in space (the copies of a pole): such a
/// triangle is never flipped or refined.
fn collapsed(s: &Points, [a, b, c]: [u32; 3]) -> bool {
    let at = |k: u32| s.at.get(k as usize).copied();
    match (at(a), at(b), at(c)) {
        (Some(pa), Some(pb), Some(pc)) => pa == pb || pb == pc || pc == pa,
        _ => true,
    }
}

/// Each point's other copy in the face ([`Mesh::twin`]); a pole's copies are not told apart by
/// their triangles, and have none.
fn twins(s: &Points) -> Vec<u32> {
    let mut named: Vec<(u32, u32)> = (0u32..)
        .zip(s.mesh.iter().zip(&s.pole))
        .filter_map(|(k, (m, pole))| Some((m.filter(|_| !pole)?, k)))
        .collect();
    named.sort_unstable();
    let mut twin = vec![NONE; s.mesh.len()];
    for w in named.windows(2) {
        let &[(m, i), (n, j)] = w else { continue };
        if m == n {
            for (a, b) in [(i, j), (j, i)] {
                if let Some(t) = twin.get_mut(a as usize) {
                    *t = b;
                }
            }
        }
    }
    twin
}

/// The depth of the ring side `e` (how often it was halved), `None` for a side on no ring.
fn ring_depth(s: &Points, (i, j): (u32, u32)) -> Option<u8> {
    s.ring
        .iter()
        .find(|r| r.0 == [i, j] || r.0 == [j, i])
        .map(|r| r.1)
}

/// The face's triangulation as shaping changes it in place (the pin's `Mesh`): the triangles,
/// each side's one or two triangles, the kept sides (boundary segments, crease sides, ring
/// sides), and each triangle's state.
struct Mesh {
    tris: Vec<[u32; 3]>,
    sides: SideMap,
    kept: SideSet,
    /// Of a face held to the chord, the other copy of each point its boundary has twice (a
    /// seam's, a period apart in `uv`, one point of the mesh), [`NONE`] for any other.
    twin: Option<Vec<u32>>,
    /// A pole cap's fan: never flipped or refined.
    frozen: Vec<bool>,
    /// Given up on until it changes.
    stuck: Vec<bool>,
    /// Its chord reading, once read, until it changes.
    read: Vec<Option<Read>>,
    /// The sides [`Mesh::flip`] has looked at, for the caller's stop ([`STOP_EVERY`]).
    looked: u32,
}

impl Mesh {
    fn new(
        s: &Points,
        tris: &[[u32; 3]],
        fan: impl Fn([u32; 3]) -> bool,
    ) -> Result<Self, CdtError> {
        let n = tris.len();
        let mut kept =
            SideSet::with_capacity_and_hasher(s.segments.len(), BuildHasherDefault::default());
        kept.extend(s.segments.iter().map(|&[i, j]| key(i, j)));
        let mut m = Self {
            tris: tris.to_vec(),
            sides: SideMap::with_capacity_and_hasher(n * 2, BuildHasherDefault::default()),
            kept,
            twin: None,
            frozen: tris.iter().map(|&t| fan(t)).collect(),
            stuck: vec![false; n],
            read: vec![None; n],
            looked: 0,
        };
        for ti in 0..n {
            m.link(u32::try_from(ti).map_err(|_| CdtError::Lost)?);
        }
        Ok(m)
    }

    fn kept(&self, e: (u32, u32)) -> bool {
        self.kept.contains(&e)
    }

    fn is_frozen(&self, ti: u32) -> bool {
        self.frozen.get(ti as usize).copied().unwrap_or(false)
    }

    fn is_stuck(&self, ti: u32) -> bool {
        self.stuck.get(ti as usize).copied().unwrap_or(true)
    }

    fn give_up(&mut self, ti: u32) {
        if let Some(x) = self.stuck.get_mut(ti as usize) {
            *x = true;
        }
    }

    /// Triangle `ti`'s chord reading, read once until it changes.
    fn reading(
        &mut self,
        ti: u32,
        s: &Points,
        read: &Reader<'_>,
        boundary: &mut Option<Vec<[u32; 2]>>,
    ) -> Result<Read, CdtError> {
        if let Some(Some(r)) = self.read.get(ti as usize) {
            return Ok(r.clone());
        }
        let t = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
        let r = read.read(s, t, boundary).ok_or(CdtError::Lost)?;
        if let Some(slot) = self.read.get_mut(ti as usize) {
            *slot = Some(r.clone());
        }
        Ok(r)
    }

    fn link(&mut self, ti: u32) {
        let Some(&[a, b, c]) = self.tris.get(ti as usize) else {
            return;
        };
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let e = self.sides.entry(key(p, q)).or_insert([NONE, NONE]);
            *e = match *e {
                [NONE, _] => [ti, NONE],
                [t, NONE] if t != NONE - 1 => [t, ti],
                _ => MANY,
            };
        }
    }

    fn unlink(&mut self, ti: u32) {
        let Some(&[a, b, c]) = self.tris.get(ti as usize) else {
            return;
        };
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let k = key(p, q);
            if let Some(e) = self.sides.get_mut(&k) {
                if *e == MANY {
                    continue;
                }
                *e = match *e {
                    [x, y] if x == ti => [y, NONE],
                    [x, y] if y == ti => [x, NONE],
                    other => other,
                };
                if e[0] == NONE {
                    self.sides.remove(&k);
                }
            }
        }
    }

    /// Puts triangle `t` in slot `ti` (a new slot at the end), linked, its state new, a fan
    /// where `frozen`.
    fn set(&mut self, ti: u32, t: [u32; 3], frozen: bool) {
        let i = ti as usize;
        if i < self.tris.len() {
            self.unlink(ti);
            if let Some(slot) = self.tris.get_mut(i) {
                *slot = t;
            }
            if let Some(f) = self.frozen.get_mut(i) {
                *f = frozen;
            }
            self.renew(ti);
        } else {
            self.tris.push(t);
            self.frozen.push(frozen);
            self.stuck.push(false);
            self.read.push(None);
        }
        self.link(ti);
    }

    /// Triangle `ti` changed: not given up on, not read.
    fn renew(&mut self, ti: u32) {
        if let Some(x) = self.stuck.get_mut(ti as usize) {
            *x = false;
        }
        if let Some(r) = self.read.get_mut(ti as usize) {
            *r = None;
        }
    }

    /// The other triangle on the side `a b` than `ti`.
    fn across(&self, a: u32, b: u32, ti: u32) -> Option<u32> {
        let e = self.sides.get(&key(a, b))?;
        if *e == MANY {
            return None;
        }
        e.iter().copied().find(|&x| x != ti && x != NONE)
    }

    /// Whether a side `a b` would be another side's twin: the same two points of the mesh,
    /// joined across the seam. Both sheets of a face thinner than its triangles are long would
    /// have it, four triangles on one chord.
    fn doubles(&self, a: u32, b: u32) -> bool {
        let Some(twins) = &self.twin else {
            return false;
        };
        let twin = |i: u32| twins.get(i as usize).copied().unwrap_or(NONE);
        let (ta, tb) = (twin(a), twin(b));
        [(ta, b), (a, tb), (ta, tb)]
            .into_iter()
            .any(|(p, q)| p != NONE && q != NONE && self.sides.contains_key(&key(p, q)))
    }

    /// The next slot.
    fn next(&self, ahead: usize) -> Result<u32, CdtError> {
        u32::try_from(self.tris.len() + ahead).map_err(|_| CdtError::Lost)
    }

    /// Flips the sides in `queue` that break the surface's Delaunay rule, and those that then
    /// do, at most `left` times (the pin's `Mesh::flip`): a side on no kept line, between two
    /// triangles of no fan, whose two opposite corners see it in space at more than half a turn
    /// together (past [`FLIP_MARGIN`]), where both new triangles keep their turn in `uv` and, on
    /// a face held to it, the chord the two old ones hold. A unit of `budget` a flip, paid before
    /// the triangles are read and so for one turned down too. The triangles changed.
    ///
    /// # Errors
    ///
    /// As [`shape`]'s.
    fn flip(
        &mut self,
        s: &Points,
        mut queue: Vec<(u32, u32)>,
        mut left: usize,
        (read, boundary): (&Reader<'_>, &mut Option<Vec<[u32; 2]>>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<u32>, Halt> {
        let at = |k: u32| s.at.get(k as usize).copied().ok_or(CdtError::Lost);
        let xy = |k: u32| s.xy.get(k as usize).copied().ok_or(CdtError::Lost);
        let mut changed = Vec::new();
        while let Some(e) = queue.pop() {
            if left == 0 {
                break;
            }
            self.looked = self.looked.wrapping_add(1);
            if self.looked.is_multiple_of(STOP_EVERY) {
                stop.check()?;
            }
            if self.kept(e) {
                continue;
            }
            let Some(&[t1, t2]) = self.sides.get(&e) else {
                continue;
            };
            if t2 == NONE || [t1, t2] == MANY || self.is_frozen(t1) || self.is_frozen(t2) {
                continue;
            }
            let (Some(&ta), Some(&tb)) = (self.tris.get(t1 as usize), self.tris.get(t2 as usize))
            else {
                return Err(CdtError::Lost.into());
            };
            // `ta` as `a b c` with the side `a b`, and `d` the far corner of `tb`.
            let Some([a, b, c]) = (0..3)
                .map(|k| turn(ta, k))
                .find(|&[x, y, _]| key(x, y) == e)
            else {
                continue;
            };
            let Some(d) = tb.into_iter().find(|&x| x != a && x != b) else {
                continue;
            };
            if c == d
                || self.sides.contains_key(&key(c, d))
                || self.doubles(c, d)
                || collapsed(s, ta)
                || collapsed(s, tb)
            {
                continue;
            }
            let (pa, pb, pc, pd) = (at(a)?, at(b)?, at(c)?, at(d)?);
            if !past_half_turn([pc, pa, pb], [pd, pb, pa]) {
                continue;
            }
            let (qa, qb, qc, qd) = (xy(a)?, xy(b)?, xy(c)?, xy(d)?);
            if orient(qa, qd, qc) <= 0.0 || orient(qd, qb, qc) <= 0.0 || pc == pd {
                continue;
            }
            // Paid before the readings below, at most four: a flip turned down for them is work.
            budget.charge(1)?;
            let new = [[a, d, c], [d, b, c]];
            let mut made = [None, None];
            // Held to the chord: not where two triangles that hold it would make one that does
            // not. Where the face is thinner than its triangles are long, the corners facing a
            // side are on the sheet across, and the triangle to them leaves the surface.
            // perf: a chord reading of both new triangles for each flip; the queue reads them
            // no more.
            if self.twin.is_some() {
                for (r, t) in made.iter_mut().zip(new) {
                    *r = Some(read.read(s, t, boundary).ok_or(CdtError::Lost)?);
                }
                let holds = |r: &Read| matches!(r, Read::Holds(_));
                if !made.iter().flatten().all(holds)
                    && holds(&self.reading(t1, s, read, boundary)?)
                    && holds(&self.reading(t2, s, read, boundary)?)
                {
                    continue;
                }
            }
            left -= 1;
            // Both taken out before either is put back: a side of one new triangle is on the
            // other old one till then.
            self.unlink(t1);
            self.unlink(t2);
            for ((ti, t), r) in [t1, t2].into_iter().zip(new).zip(made) {
                if let Some(slot) = self.tris.get_mut(ti as usize) {
                    *slot = t;
                }
                self.renew(ti);
                if let Some(slot) = self.read.get_mut(ti as usize) {
                    *slot = r;
                }
                self.link(ti);
            }
            changed.extend([t1, t2]);
            queue.extend([key(a, d), key(d, b), key(b, c), key(c, a)]);
        }
        Ok(changed)
    }

    /// Where the walk from triangle `from` to `q` (in the scaled `uv`) ends (the pin's
    /// `locate`): a unit of `budget` a step.
    fn locate(
        &self,
        s: &Points,
        from: u32,
        q: Point2,
        budget: &mut Budget,
    ) -> Result<Located, CdtError> {
        let xy = |k: u32| s.xy.get(k as usize).copied().ok_or(CdtError::Lost);
        let mut t = from;
        for _ in 0..WALK_STEPS {
            budget.charge(1)?;
            let tri = *self.tris.get(t as usize).ok_or(CdtError::Lost)?;
            let ps = [xy(tri[0])?, xy(tri[1])?, xy(tri[2])?];
            let size = (0..3)
                .map(|k| {
                    let [p0, p1, _] = turn_points(ps, k);
                    p0.distance(p1)
                })
                .fold(0.0, f64::max);
            let mut out = None;
            let mut on = None;
            for k in 0..3 {
                let [a, b, _] = turn(tri, k);
                let [pa, pb, _] = turn_points(ps, k);
                let len = pa.distance(pb);
                if len.is_nan() || len <= 0.0 {
                    continue;
                }
                let side = orient(pa, pb, q) / len;
                if side < -ON_SIDE * size {
                    out = Some((a, b));
                    break;
                }
                if side <= ON_SIDE * size {
                    on = Some((a, b));
                }
            }
            match out {
                None => {
                    return Ok(on.map_or(Located::Inside(t), |(a, b)| Located::OnSide(t, a, b)));
                }
                Some((a, b)) => {
                    if self.kept(key(a, b)) {
                        return Ok(Located::Beyond(a, b));
                    }
                    match self.across(a, b, t) {
                        Some(next) => t = next,
                        None => return Ok(Located::Beyond(a, b)),
                    }
                }
            }
        }
        Ok(Located::Lost)
    }

    /// The triangles [`Mesh::insert`] makes of the point `n` put at `at`, in its order.
    fn parts(&self, at: Located, n: u32) -> Result<Vec<[u32; 3]>, CdtError> {
        match at {
            Located::Inside(ti) => {
                let [a, b, c] = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
                Ok(vec![[a, b, n], [b, c, n], [c, a, n]])
            }
            Located::OnSide(ti, x, y) => {
                let far = |t: u32| -> Result<u32, CdtError> {
                    let tri = self.tris.get(t as usize).ok_or(CdtError::Lost)?;
                    let v = tri.iter().copied().find(|&v| v != x && v != y);
                    v.ok_or(CdtError::Lost)
                };
                let c = far(ti)?;
                let mut out = vec![[x, n, c], [n, y, c]];
                if let Some(tj) = self.across(x, y, ti) {
                    let d = far(tj)?;
                    out.extend([[y, n, d], [n, x, d]]);
                }
                Ok(out)
            }
            Located::Beyond(..) | Located::Lost => Ok(Vec::new()),
        }
    }

    /// The chord readings of the triangles [`Mesh::parts`] tells of.
    // perf: a reading of each triangle a point makes, on a face held to the chord alone; the
    // queue reads them no more.
    fn parts_read(
        &self,
        s: &Points,
        at: Located,
        n: u32,
        read: &Reader<'_>,
        boundary: &mut Option<Vec<[u32; 2]>>,
    ) -> Result<Vec<Read>, CdtError> {
        self.parts(at, n)?
            .into_iter()
            .map(|t| read.read(s, t, boundary).ok_or(CdtError::Lost))
            .collect()
    }

    /// Puts the point `n` in triangle `ti`, or on its side `x y` (a kept one only where `kept`
    /// says so): the triangles made, and the sides facing the new point (to flip). `None` where
    /// it may not be put there. Each part of a fan is a fan.
    #[allow(clippy::type_complexity)]
    fn insert(
        &mut self,
        at: Located,
        n: u32,
        kept: bool,
    ) -> Result<Option<(Vec<u32>, Vec<(u32, u32)>)>, CdtError> {
        match at {
            Located::Inside(ti) => {
                let [a, b, c] = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
                let f = self.is_frozen(ti);
                let (t2, t3) = (self.next(0)?, self.next(1)?);
                self.set(ti, [a, b, n], f);
                self.set(t2, [b, c, n], f);
                self.set(t3, [c, a, n], f);
                Ok(Some((
                    vec![ti, t2, t3],
                    vec![key(a, b), key(b, c), key(c, a)],
                )))
            }
            Located::OnSide(ti, x, y) => {
                if self.kept(key(x, y)) && !kept {
                    return Ok(None);
                }
                let tj = self.across(x, y, ti);
                let tri = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
                let Some(c) = tri.into_iter().find(|&v| v != x && v != y) else {
                    return Err(CdtError::Lost);
                };
                let d = match tj {
                    Some(tj) => {
                        let o = *self.tris.get(tj as usize).ok_or(CdtError::Lost)?;
                        Some((
                            tj,
                            o.into_iter()
                                .find(|&v| v != x && v != y)
                                .ok_or(CdtError::Lost)?,
                        ))
                    }
                    None => None,
                };
                let fi = self.is_frozen(ti);
                // `x y c` on one side, `y x d` on the other: each in two at the new point.
                let t3 = self.next(0)?;
                self.set(ti, [x, n, c], fi);
                self.set(t3, [n, y, c], fi);
                let mut made = vec![ti, t3];
                let mut facing = vec![key(y, c), key(c, x)];
                if let Some((tj, d)) = d {
                    let fj = self.is_frozen(tj);
                    let t4 = self.next(0)?;
                    self.set(tj, [y, n, d], fj);
                    self.set(t4, [n, x, d], fj);
                    made.extend([tj, t4]);
                    facing.extend([key(x, d), key(d, y)]);
                }
                Ok(Some((made, facing)))
            }
            Located::Beyond(..) | Located::Lost => Ok(None),
        }
    }

    /// Halves the kept side `x y` (a crease's or a ring's) in the face at its middle in `uv`, on
    /// the surface: the side's lists in `s` ([`crate::curved::split`]) and the triangles on it.
    #[allow(clippy::type_complexity)]
    fn halve(
        &mut self,
        s: &mut Points,
        (x, y): (u32, u32),
        sh: &Shaping<'_>,
    ) -> Result<Option<(Vec<u32>, Vec<(u32, u32)>)>, CdtError> {
        let Some(&[t1, t2]) = self.sides.get(&key(x, y)) else {
            return Ok(None);
        };
        if [t1, t2] == MANY {
            return Ok(None);
        }
        // The triangle with the side in its turn, the other one's beyond it.
        let mut on = None;
        for ti in [t1, t2] {
            if ti == NONE {
                continue;
            }
            let tri = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
            if let Some([p, q, _]) = (0..3)
                .map(|k| turn(tri, k))
                .find(|&[p, q, _]| key(p, q) == key(x, y))
            {
                on = Some((ti, p, q));
                break;
            }
        }
        let Some((ti, p, q)) = on else {
            return Ok(None);
        };
        let n = u32::try_from(s.uv.len()).map_err(|_| CdtError::Lost)?;
        crate::curved::split(s, &[[x, y]], sh.surface).ok_or(CdtError::Lost)?;
        let uv = *s.uv.get(n as usize).ok_or(CdtError::Lost)?;
        s.xy.push(sh.chart.xy(uv));
        self.kept.remove(&key(x, y));
        self.kept.extend([key(x, n), key(n, y)]);
        self.insert(Located::OnSide(ti, p, q), n, true)
    }

    /// Halves the ring side `e` in the face (the pin's `split_ring`): unless a corner of the two
    /// triangles on it lies nearer the new point than `crowd`, which leaves all as it was.
    #[allow(clippy::type_complexity)]
    fn split_ring(
        &mut self,
        s: &mut Points,
        e: (u32, u32),
        sh: &Shaping<'_>,
        crowd: f64,
    ) -> Result<Option<(Vec<u32>, Vec<(u32, u32)>)>, CdtError> {
        let Some(&[t1, t2]) = self.sides.get(&e) else {
            return Ok(None);
        };
        if t2 == NONE || [t1, t2] == MANY {
            return Ok(None);
        }
        let (a, b) = (
            s.uv.get(e.0 as usize).ok_or(CdtError::Lost)?,
            s.uv.get(e.1 as usize).ok_or(CdtError::Lost)?,
        );
        let p = sh
            .surface
            .point(Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y)));
        for ti in [t1, t2] {
            let tri = *self.tris.get(ti as usize).ok_or(CdtError::Lost)?;
            for k in tri {
                if (*s.at.get(k as usize).ok_or(CdtError::Lost)? - p).length() < crowd {
                    return Ok(None);
                }
            }
        }
        self.halve(s, e, sh)
    }

    /// Whether a corner of triangle `tj` or of a triangle across one of its sides lies nearer
    /// `p` than `crowd` in space (the pin's crowd rule).
    fn crowds(&self, s: &Points, tj: u32, p: Point3, crowd: f64) -> Result<bool, CdtError> {
        let tri = *self.tris.get(tj as usize).ok_or(CdtError::Lost)?;
        let mut around = vec![tri];
        for k in 0..3 {
            let [x, y, _] = turn(tri, k);
            if let Some(o) = self.across(x, y, tj) {
                around.push(*self.tris.get(o as usize).ok_or(CdtError::Lost)?);
            }
        }
        for v in around.into_iter().flatten() {
            if (*s.at.get(v as usize).ok_or(CdtError::Lost)? - p).length() < crowd {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The corners `p` turned to start at corner `k`.
fn turn_points(p: [Point2; 3], k: usize) -> [Point2; 3] {
    let [a, b, c] = p;
    match k % 3 {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    }
}

/// The kept sides the point `p` (located `at`) encroaches on (the pin's `encroaches`): the one
/// the walk stopped past, and those of the triangle it lands in and of that triangle's
/// neighbours (but a pole's fan, which owns its sides) that it lies in the diametral ball of in
/// space, for a segment; for a ring side, in its lens (Shewchuk, "Delaunay refinement mesh
/// generation", 1997, §3.4: the points that see it at more than half a turn less twice `min`),
/// since a ring side is never cut: a point outside the lens on its bisector makes the triangle on
/// it keep `min` at its ends.
fn encroaches(
    m: &Mesh,
    s: &Points,
    at: Located,
    p: Option<Point3>,
    min: f64,
) -> Result<Vec<(u32, u32)>, CdtError> {
    let mut near = Vec::new();
    match at {
        Located::Beyond(x, y) => near.push(key(x, y)),
        Located::Inside(tj) | Located::OnSide(tj, ..) => {
            let Some(p) = p else { return Ok(near) };
            let tri = *m.tris.get(tj as usize).ok_or(CdtError::Lost)?;
            let mut around = vec![tj];
            for k in 0..3 {
                let [x, y, _] = turn(tri, k);
                around.extend(m.across(x, y, tj));
            }
            for tk in around {
                if m.is_frozen(tk) {
                    continue;
                }
                let tri = *m.tris.get(tk as usize).ok_or(CdtError::Lost)?;
                for k in 0..3 {
                    let [x, y, _] = turn(tri, k);
                    let e = key(x, y);
                    if !m.kept(e) || near.contains(&e) {
                        continue;
                    }
                    let px = *s.at.get(x as usize).ok_or(CdtError::Lost)?;
                    let py = *s.at.get(y as usize).ok_or(CdtError::Lost)?;
                    if px == py {
                        continue;
                    }
                    let inside = if ring_depth(s, e).is_some() {
                        corner_angle([p, px, py], 0) > core::f64::consts::PI - 2.0 * min
                    } else {
                        (p - px).dot(p - py) < 0.0
                    };
                    if inside {
                        near.push(e);
                    }
                }
            }
        }
        Located::Lost => {}
    }
    Ok(near)
}

/// Whether the triangle `p` is lower than `chord` over its longest side: its smallest height,
/// `|ab x ac| / longest`, is under `chord` (the pin's `narrower_than`).
pub(crate) fn narrower_than(p: [Point3; 3], chord: f64) -> bool {
    let [a, b, c] = p;
    let longest = (b - a).length().max((c - b).length()).max((a - c).length());
    (b - a).cross(c - a).length() < chord * longest
}

/// The face's edge segments (neither a crease's nor a pole cap's ring side), each its smaller
/// index first, sorted, and which points are the loops' (the edges' points as gathered).
struct EdgeSides {
    sides: Vec<(u32, u32)>,
    on_loop: Vec<bool>,
    /// Whether each point is one of the body's vertices, where one edge ends and the next
    /// begins.
    vertex: Vec<bool>,
}

impl EdgeSides {
    fn of(s: &Points) -> Self {
        let key = |[i, j]: [u32; 2]| (i.min(j), i.max(j));
        let mut not_edge: Vec<(u32, u32)> = s
            .creases
            .iter()
            .copied()
            .chain(s.ring.iter().map(|r| r.0))
            .map(key)
            .collect();
        not_edge.sort_unstable();
        let mut sides: Vec<(u32, u32)> = s
            .segments
            .iter()
            .copied()
            .map(key)
            .filter(|k| not_edge.binary_search(k).is_err())
            .collect();
        sides.sort_unstable();
        let mut on_loop = vec![false; s.uv.len()];
        for &i in s.loops().flatten() {
            if let Some(k) = on_loop.get_mut(i as usize) {
                *k = true;
            }
        }
        let vertex = s
            .mesh
            .iter()
            .map(|m| m.is_some_and(|m| (m as usize) < s.vertices))
            .collect();
        Self {
            sides,
            on_loop,
            vertex,
        }
    }

    /// Whether `t` is of the loops' points alone and no ear of one curve: a sliver across the
    /// face where it is narrow. An ear has two sides on an edge, its height that curve's sag,
    /// and is cut. Two sides meeting at a vertex are on two edges, and where one of them is a
    /// whole edge (vertex to vertex) shorter than `chord`, that edge is the face's own width
    /// there: the face is narrower than the chord, and a cut of the other side halves it toward
    /// a sliver no wider (each half again), so it is a sliver too. `at` is each point's place
    /// in space.
    fn sliver(&self, t: [u32; 3], at: &[Point3], chord: f64) -> bool {
        let looped = t
            .iter()
            .all(|&i| self.on_loop.get(i as usize).copied().unwrap_or(false));
        let [a, b, c] = t;
        let on = |x: u32, y: u32| self.sides.binary_search(&(x.min(y), x.max(y))).is_ok();
        let sides = [on(a, b), on(b, c), on(c, a)];
        // The corner the two edge sides share, with their far ends.
        let ear = match sides {
            [true, true, false] => Some((b, a, c)),
            [false, true, true] => Some((c, b, a)),
            [true, false, true] => Some((a, c, b)),
            _ => None,
        };
        let vertex = |k: u32| self.vertex.get(k as usize).copied().unwrap_or(false);
        // A whole edge, vertex to vertex, shorter than the chord.
        let short = |x: u32, y: u32| match (at.get(x as usize), at.get(y as usize)) {
            (Some(&p), Some(&q)) => vertex(y) && (q - p).length() < chord,
            _ => false,
        };
        let across_vertex = ear.is_some_and(|(k, x, y)| vertex(k) && (short(k, x) || short(k, y)));
        looped && (sides.iter().filter(|&&x| x).count() <= 1 || across_vertex)
    }
}

/// Whether the ring side `side`, halved `depth` times, is halved in the face: its fan's angle at
/// the pole halved still keeps `min` (the pin's `split_ring`). `None` for an index out of range.
fn halves(s: &Points, [i, j]: [u32; 2], depth: u8, min: f64) -> Option<bool> {
    if depth >= MOST_RING_SPLITS {
        return Some(false);
    }
    let Some(apex) = s
        .fans
        .iter()
        .find(|t| t.contains(&i) && t.contains(&j))
        .and_then(|t| t.iter().copied().find(|&k| k != i && k != j))
    else {
        return Some(false);
    };
    if !*s.pole.get(apex as usize)? {
        return Some(false);
    }
    let at = |k: u32| s.at.get(k as usize).copied();
    Some(0.5 * corner_angle([at(apex)?, at(i)?, at(j)?], 0) >= min)
}

/// The off-centre of the ring side `e` (Üngör, "Off-centers: a new type of Steiner points for
/// computing size-optimal quality-guaranteed Delaunay triangulations", 2004; the pin's
/// `off_centre`), in the scaled `uv`: on the side's bisector toward the face, at the height over
/// it from which it is seen at half a turn less twice `min` (a hair more, [`OFF_CENTRE_MARGIN`]),
/// carried to `uv` by the affine map of the triangle beyond the side (no fan), with that
/// triangle to walk from. `None` where there is no such triangle, or the point would lie past
/// its far corner.
fn off_centre(
    m: &Mesh,
    s: &Points,
    e: (u32, u32),
    min: f64,
) -> Result<Option<(u32, Point2)>, CdtError> {
    let Some(&ts) = m.sides.get(&e) else {
        return Ok(None);
    };
    if ts == MANY {
        return Ok(None);
    }
    let Some(other) = ts.into_iter().find(|&t| t != NONE && !m.is_frozen(t)) else {
        return Ok(None);
    };
    let tri = *m.tris.get(other as usize).ok_or(CdtError::Lost)?;
    let (i, j) = e;
    let Some(c) = tri.into_iter().find(|&k| k != i && k != j) else {
        return Err(CdtError::Lost);
    };
    let at = |k: u32| s.at.get(k as usize).copied().ok_or(CdtError::Lost);
    let xy = |k: u32| s.xy.get(k as usize).copied().ok_or(CdtError::Lost);
    let (px, py, pc) = (at(i)?, at(j)?, at(c)?);
    let length = (py - px).length();
    if length.is_nan() || length <= 0.0 {
        return Ok(None);
    }
    let along = (py - px) * (1.0 / length);
    let mid = px + (py - px) * 0.5;
    let w = pc - mid;
    let reach = (w - along * w.dot(along)).length();
    let height = 0.5 * length * tan(min * (1.0 + OFF_CENTRE_MARGIN));
    let f = height / reach;
    if f.is_nan() || f >= 1.0 {
        return Ok(None);
    }
    // `mid + f (w - (w . along) along)`, in the triangle's weights.
    let h = f * w.dot(along) / length;
    let (wx, wy, wc) = (0.5 * (1.0 - f) + h, 0.5 * (1.0 - f) - h, f);
    let (a, b, d) = (xy(i)?, xy(j)?, xy(c)?);
    Ok(Some((
        other,
        Point2::new(
            wx * a.x + wy * b.x + wc * d.x,
            wx * a.y + wy * b.y + wc * d.y,
        ),
    )))
}

/// No triangle on that side of a side ([`Mesh`]).
const NONE: u32 = u32::MAX;

/// A side on more than two triangles, which no flip takes ([`Mesh`]).
const MANY: [u32; 2] = [NONE - 1, NONE - 1];

/// A triangulation's sides by their ends, hashed by [`SideHasher`].
type SideMap = std::collections::HashMap<(u32, u32), [u32; 2], BuildHasherDefault<SideHasher>>;

/// A set of sides by their ends, hashed by [`SideHasher`].
type SideSet = std::collections::HashSet<(u32, u32), BuildHasherDefault<SideHasher>>;

/// Fibonacci hashing of a side's two indices (Knuth, TAOCP 6.4): each word is mixed in and
/// multiplied by 2^64 over the golden ratio. The keys are indices made here, never input, so a
/// keyed hash buys nothing; the flips look a side up several times each, and
/// [`crate::curved::refine`] a triangle's three each round.
#[derive(Default)]
pub(crate) struct SideHasher(u64);

impl std::hash::Hasher for SideHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u32(u32::from(b));
        }
    }

    fn write_u32(&mut self, i: u32) {
        self.0 = (self.0.rotate_left(32) ^ u64::from(i)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
}

/// The face's sharpest triangle as named when it is left short of `min`: the triangles
/// shaping answers for, and those sharpest at a corner of the boundary between two of its
/// segments, which shaping leaves as they are (the pin's `ShapeLimit::Corner`), with whether
/// such a corner is sharper than `min`.
pub(crate) fn sharpest_named(
    s: &Points,
    tris: &[[u32; 3]],
    min: f64,
    zone: f64,
) -> Option<(f64, bool)> {
    let segs = sorted_segments(s);
    let seg = |e: (u32, u32)| segs.binary_search(&e).is_ok();
    let mut least = core::f64::consts::FRAC_PI_3;
    let mut corner = false;
    for t in tris {
        match measured(s, *t, zone, &seg)? {
            Measured::Unanswered => {}
            Measured::Angle(a) => least = least.min(a),
            Measured::Corner(a) => {
                least = least.min(a);
                corner |= a < min;
            }
        }
    }
    Some((least, corner))
}

/// A triangle's smallest angle as shaping sees it.
enum Measured {
    /// A corner on a pole, or every side within the zone (a point to the body).
    Unanswered,
    /// Its smallest angle, at a corner between two boundary segments.
    Corner(f64),
    /// Its smallest angle, elsewhere.
    Angle(f64),
}

/// `t`'s smallest angle in space, or infinity for a triangle shaping does not answer for: a
/// corner on a pole, every side within the zone (a point to the body), or its sharpest corner
/// between two boundary segments (`seg`, by a side's ends, the smaller first).
fn answerable(s: &Points, t: [u32; 3], zone: f64, seg: &dyn Fn((u32, u32)) -> bool) -> Option<f64> {
    Some(match measured(s, t, zone, seg)? {
        Measured::Angle(a) => a,
        Measured::Unanswered | Measured::Corner(_) => f64::INFINITY,
    })
}

/// `t`'s smallest angle in space and where it is.
fn measured(
    s: &Points,
    t: [u32; 3],
    zone: f64,
    seg: &dyn Fn((u32, u32)) -> bool,
) -> Option<Measured> {
    let c = corners(s, t)?;
    if c.pole.iter().any(|&p| p) {
        return Some(Measured::Unanswered);
    }
    let [a, b, d] = c.at;
    let longest = (b - a).length().max((d - b).length()).max((a - d).length());
    if longest <= zone {
        return Some(Measured::Unanswered);
    }
    let mut best = (f64::INFINITY, 0);
    for k in 0..3 {
        let angle = corner_angle(c.at, k);
        if angle < best.0 {
            best = (angle, k);
        }
    }
    let (angle, k) = best;
    let at = |i: usize| t.get(i % 3).copied().unwrap_or(0);
    let side = |x: u32, y: u32| seg(key(x, y));
    if side(at(k), at(k + 1)) && side(at(k), at(k + 2)) {
        return Some(Measured::Corner(angle));
    }
    Some(Measured::Angle(angle))
}

/// The angle in space at corner `k` of the triangle `p`.
fn corner_angle(p: [Point3; 3], k: usize) -> f64 {
    let at = |i: usize| p.get(i % 3).copied().unwrap_or(Point3::ORIGIN);
    let (o, u, v) = (at(k), at(k + 1), at(k + 2));
    let (x, y) = (u - o, v - o);
    atan2(x.cross(y).length(), x.dot(y))
}

/// Whether the angles at the first corners of `p` and `q` add to more than half a turn by more
/// than [`FLIP_MARGIN`] of it (the pin's `angle(pc, pa, pb) + angle(pd, pb, pa)` test). For two
/// angles of `[0, PI]` the sum is past half a turn by `e` just when the sine of the sum is
/// `-sin e`, and `sin e` is `e` to far below a rounding at the margin: the sine of the sum from
/// the sides' cross and dot products, without the two arctangents.
fn past_half_turn(p: [Point3; 3], q: [Point3; 3]) -> bool {
    let sin_cos = |[o, u, v]: [Point3; 3]| {
        let (x, y) = (u - o, v - o);
        let r = x.length() * y.length();
        (x.cross(y).length() / r, x.dot(y) / r)
    };
    let ((sp, cp), (sq, cq)) = (sin_cos(p), sin_cos(q));
    // The excess `e = a + b - PI` of `[-PI, PI]` has `sin e = -sin(a + b)` and `cos e = -cos(a + b)`.
    let (sin_e, cos_e) = (-(sp * cq + cp * sq), -(cp * cq - sp * sq));
    // An excess past a quarter turn either way (`cos e < 0`) is a sum of two obtuse angles past
    // three quarters of a turn, which flips, or of two acute ones under a quarter, which does
    // not. Within a quarter turn, past the margin. NaN (a corner on one of its sides' ends) is
    // no flip.
    if cos_e < 0.0 {
        cp < 0.0 && cq < 0.0
    } else {
        sin_e > core::f64::consts::PI * FLIP_MARGIN
    }
}

/// The segments of `s` as sorted index pairs, each its smaller index first.
fn sorted_segments(s: &Points) -> Vec<(u32, u32)> {
    let mut segs: Vec<(u32, u32)> = s
        .segments
        .iter()
        .map(|&[i, j]| (i.min(j), i.max(j)))
        .collect();
    segs.sort_unstable();
    segs
}

/// Whether the side `[i, j]` of `s` is a segment of a cusp strip's unresolved part
/// ([`crate::curved::is_unresolved`]): a point on it would stand nearer the strip's other edge
/// than the two edges are true to the face. `false` for an index out of range.
fn unresolved(s: &Points, i: u32, j: u32) -> bool {
    match (s.at.get(i as usize), s.at.get(j as usize)) {
        (Some(&p), Some(&q)) => crate::curved::is_unresolved(s, p, q),
        _ => false,
    }
}

/// Whether the side `[i, j]` of `s` is longer than [`SHORTEST`] zones in space, so a point may
/// cut it.
fn long_enough(s: &Points, i: u32, j: u32, zone: f64) -> Result<bool, CdtError> {
    let at = |k: u32| s.at.get(k as usize).copied().ok_or(CdtError::Lost);
    Ok((at(j)? - at(i)?).length() > SHORTEST * zone)
}

/// The segment `[i, j]` of `s` as the mesh index pair of its edge's points, where it may be
/// cut: both ends on an edge, not both on a pole (a segment of the pole's line; one from the
/// pole's vertex along an edge is the edge's, PF6108), longer than [`SHORTEST`] zones in
/// space, and not in a cusp strip's unresolved part ([`unresolved`]).
pub(crate) fn cuttable(s: &Points, i: u32, j: u32, zone: f64) -> Option<[u32; 2]> {
    if !long_enough(s, i, j, zone).ok()? || unresolved(s, i, j) {
        return None;
    }
    let (i, j) = (i as usize, j as usize);
    if *s.pole.get(i)? && *s.pole.get(j)? {
        return None;
    }
    let (a, b) = ((*s.mesh.get(i)?)?, (*s.mesh.get(j)?)?);
    Some([a.min(b), a.max(b)])
}

/// The centre of the circle through `a b c` and its radius, `None` for a degenerate triangle.
fn circle(a: Point2, b: Point2, c: Point2) -> Option<(Point2, f64)> {
    let (bx, by) = (b.x - a.x, b.y - a.y);
    let (cx, cy) = (c.x - a.x, c.y - a.y);
    let d = 2.0 * (bx * cy - by * cx);
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let ux = (cy * b2 - by * c2) / d;
    let uy = (bx * c2 - cx * b2) / d;
    let r = sqrt(ux * ux + uy * uy);
    (ux.is_finite() && uy.is_finite() && r > 0.0).then(|| (Point2::new(a.x + ux, a.y + uy), r))
}

/// The barycentric weights of the circumcentre in space of the triangle `p`, which carry it
/// to the face's `uv` through the triangle's own affine map (the pin's point at the
/// circumcentre in space, on a surface whose `uv` is not isometric); `None` for a degenerate
/// triangle.
fn circumcentre(p: [Point3; 3]) -> Option<[f64; 3]> {
    let [a, b, c] = p;
    let (x, y, z) = (
        (c - b).length_squared(),
        (a - c).length_squared(),
        (b - a).length_squared(),
    );
    let w = [x * (y + z - x), y * (z + x - y), z * (x + y - z)];
    let sum = w[0] + w[1] + w[2];
    (sum.is_finite() && sum > 0.0).then(|| w.map(|v| v / sum))
}

/// The parameters of the point of `sh.surface` closest to `centre`, as the pin's `project`
/// finds it: damped Gauss-Newton (Levenberg-Marquardt, [`newton`]) from the guess `from`,
/// taken where it ends within `reach`. Where it ends beyond, the search goes on from a grid
/// over the surface's parameter box ([`grid`]): Gauss-Newton from its [`NEWTON_STARTS`] points
/// nearest `centre`, nearest first, until one ends within `reach` (the pin's `project_with`).
/// The point is `None` where none does, or the surface's box is unbounded along a direction
/// (the pin's `None`). Each Gauss-Newton step and each grid point is a unit of the budget.
///
/// Sample site `uv_grid_start` ([`Owed::UvGridStart`](scx_num::cert::Owed::UvGridStart), class pending: no Prove arm, so Prove
/// mode runs it too, marked): the grid is a sample of starts. The mark is the grid itself,
/// made before the first start ([`Starts::searched`]), so a search that finds nothing is
/// marked too; the caller names the face. It is also the pin's own fallback after the guess
/// misses (RD89 in the parity debt), decided after the miss, not up front; a certified foot
/// would decide up front.
fn foot(
    sh: &Shaping<'_>,
    centre: Point3,
    from: Point2,
    reach: f64,
    budget: &mut Budget,
) -> Result<Option<Point2>, Halt> {
    let domain = sh.surface.domain();
    let mut best = newton(sh, centre, from, budget)?;
    if best.is_some_and(|(_, d)| d <= reach) {
        return Ok(best.map(|(uv, _)| uv));
    }
    let (Some(ru), Some(rv)) = (box_of(domain.u), box_of(domain.v)) else {
        return Ok(None);
    };
    // Sample site uv_grid_start (Owed::UvGridStart), pending.
    let grid = grid(sh, ru, rv, budget)?;
    // The nearest starts first (in grid order where equally near), until one ends within the
    // reach: where turns of a surface pass close to each other, the nearest few can all lie on
    // the wrong turn (the pin's comment).
    let mut near: Vec<(f64, usize)> = grid
        .iter()
        .enumerate()
        .map(|(i, (q, _))| ((*q - centre).length_squared(), i))
        .collect();
    let by_distance = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
    if near.len() > NEWTON_STARTS {
        near.select_nth_unstable_by(NEWTON_STARTS, by_distance);
        near.truncate(NEWTON_STARTS);
    }
    near.sort_by(by_distance);
    for (_, i) in &near {
        let Some(&(_, start)) = grid.get(*i) else {
            continue;
        };
        if let Some((uv, d)) = newton(sh, centre, start, budget)?
            && best.is_none_or(|(_, bd)| d < bd)
        {
            best = Some((uv, d));
        }
        if best.is_some_and(|(_, d)| d <= reach) {
            break;
        }
    }
    // A start's point lies in the period the domain reports: moved by whole periods to the
    // guess's, where the triangle is (the pin's `unwrap`).
    let at = best.filter(|(_, d)| *d <= reach).map(|(uv, _)| {
        Point2::new(
            unwrap(uv.x, from.x, domain.u),
            unwrap(uv.y, from.y, domain.v),
        )
    });
    Ok(at)
}

/// Damped Gauss-Newton (Levenberg-Marquardt) for the point of `sh.surface` closest to
/// `centre`, from `from` (the pin's `newton`): its parameters and distance, `None` where the
/// surface does not evaluate at the start. It ends where a step moves the point by no more
/// than the resolution zone, or after [`PROJECT_STEPS`]; each step is a unit of the budget.
fn newton(
    sh: &Shaping<'_>,
    centre: Point3,
    from: Point2,
    budget: &mut Budget,
) -> Result<Option<(Point2, f64)>, Halt> {
    let domain = sh.surface.domain();
    let clamp = |d: ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => x.max(from),
        ParamDomain::AtMost { to, .. } => x.min(to),
        _ => x,
    };
    let confine = |q: Point2| Point2::new(clamp(domain.u, q.x), clamp(domain.v, q.y));
    let aim = centre - Point3::ORIGIN;
    let read = |q: Point2| {
        let j = sh.surface.jet::<1>(q, [Approach::Above; 2]);
        Some((j.point(), j.get(1, 0)?, j.get(0, 1)?))
    };
    let mut uv = confine(from);
    let Some((mut q, mut su, mut sv)) = read(uv) else {
        return Ok(None);
    };
    let mut dist = (aim - q).length();
    let mut lambda = 1e-6;
    for _ in 0..PROJECT_STEPS {
        budget.charge(1)?;
        let r = aim - q;
        let (a, b, c) = (su.length_squared(), su.dot(sv), sv.length_squared());
        let (g0, g1) = (su.dot(r), sv.dot(r));
        let scale = a + c;
        if scale.is_nan() || scale <= 0.0 || !scale.is_finite() {
            break;
        }
        let (a2, c2) = (a + lambda * scale, c + lambda * scale);
        let det = a2 * c2 - b * b;
        if det.is_nan() || det.abs() <= 0.0 {
            break;
        }
        let step = Point2::new((c2 * g0 - b * g1) / det, (a2 * g1 - b * g0) / det);
        let next = confine(Point2::new(uv.x + step.x, uv.y + step.y));
        let Some((nq, nsu, nsv)) = read(next) else {
            break;
        };
        let nd = (aim - nq).length();
        if nd <= dist {
            let moved = (nq - q).length();
            (uv, q, su, sv, dist) = (next, nq, nsu, nsv, nd);
            lambda = (lambda * 0.1).max(1e-12);
            if moved <= sh.zone {
                break;
            }
        } else {
            lambda *= 10.0;
            if lambda > 1e8 {
                break;
            }
        }
    }
    Ok(dist.is_finite().then_some((uv, dist)))
}

/// The parameter range of a direction the grid spans: a bounded one's ends, a closed one's
/// period from its base; `None` for a direction without both ends (the pin's grid is empty
/// there).
fn box_of(d: ParamDomain) -> Option<(f64, f64)> {
    match d {
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
        _ => None,
    }
}

/// `x` moved by whole periods to lie within half a period of `near` along a closed direction
/// (the pin's `unwrap`); as it is along any other.
fn unwrap(x: f64, near: f64, d: ParamDomain) -> f64 {
    match d {
        ParamDomain::Periodic { period, .. } if period > 0.0 => {
            x - ((x - near) / period).round() * period
        }
        _ => x,
    }
}

/// The grid of [`Shaping::starts`] over `ru x rv` (the pin's `Starts::of`): [`starts_along`]
/// in each direction, the longer list thinned (every other start, its last kept) until the
/// grid holds at most [`MAX_STARTS`], each start's point. Made once a face; each point made is
/// a unit of the budget.
fn grid<'s>(
    sh: &'s Shaping<'_>,
    ru: (f64, f64),
    rv: (f64, f64),
    budget: &mut Budget,
) -> Result<&'s [(Point3, Point2)], Halt> {
    if let Some(g) = sh.starts.0.get() {
        return Ok(g);
    }
    let knots = |axis: ParamAxis| match sh.surface {
        Surface::Nurbs(n) => Some(n.knots(axis)),
        Surface::Procedural(p) => Some(p.net().knots(axis)),
        _ => None,
    };
    let mut us = starts_along(knots(ParamAxis::U), ru);
    let mut vs = starts_along(knots(ParamAxis::V), rv);
    while us.len().saturating_mul(vs.len()) > MAX_STARTS {
        let longer = if us.len() >= vs.len() {
            &mut us
        } else {
            &mut vs
        };
        let last = longer.last().copied();
        *longer = longer.iter().step_by(2).copied().chain(last).collect();
        longer.dedup();
    }
    // perf: up to MAX_STARTS surface points once a face, only on a face where a guess missed
    // (PF3493, the pin makes its grid again on every miss).
    let mut made = Vec::with_capacity(us.len().saturating_mul(vs.len()));
    for &u in &us {
        for &v in &vs {
            budget.charge(1)?;
            let uv = Point2::new(u, v);
            let q = sh.surface.point(uv);
            if q.x.is_finite() && q.y.is_finite() && q.z.is_finite() {
                made.push((q, uv));
            }
        }
    }
    Ok(sh.starts.0.get_or_init(|| made))
}

/// The parameters along one direction, over `(a, b)`, the grid starts from (the pin's
/// `starts_along`): [`EVEN_STARTS`] even steps across the range, and where the surface has its
/// own knots along it, each span's start and [`SPAN_STARTS`] points inside it, so a surface
/// that winds several turns along the direction is searched on every turn. Sorted, once each.
fn starts_along(knots: Option<&[f64]>, (a, b): (f64, f64)) -> Vec<f64> {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut out: Vec<f64> = (0..=EVEN_STARTS)
        .map(|k| a + (b - a) * k as f64 / EVEN_STARTS as f64)
        .collect();
    if let Some(knots) = knots {
        let inside = knots.iter().copied().filter(|k| *k > lo && *k < hi);
        let mut ends: Vec<f64> = core::iter::once(lo)
            .chain(inside)
            .chain(core::iter::once(hi))
            .collect();
        ends.dedup();
        for w in ends.windows(2).take(MAX_STARTS) {
            let (Some(&k0), Some(&k1)) = (w.first(), w.get(1)) else {
                continue;
            };
            out.extend(
                (0..SPAN_STARTS).map(|j| k0 + (k1 - k0) * (j as f64 + 0.5) / SPAN_STARTS as f64),
            );
            out.push(k0);
        }
    }
    out.retain(|x| x.is_finite());
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// Twice the signed area of the triangle `a b c`.
fn orient(a: Point2, b: Point2, c: Point2) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, sqrt};
    use scx_surface::{Cylinder, Plane, Surface};

    use super::{
        EdgeSides, FLIP_MARGIN, FLOOR, Halt, Located, MOST_POINTS, Mesh, Shaped, Shaping,
        WALK_STEPS, corner_angle, foot, key, past_half_turn, shape,
    };
    use crate::ShapeLimit;
    use crate::cdt::CdtError;
    use crate::chart::Chart;
    use crate::curved::{Corners, Held, Points, Reader};
    use core::sync::atomic::{AtomicU32, Ordering::Relaxed};

    /// The chord the shaping here is run at: below every triangle's height, so none is narrow.
    const CHORD: f64 = 1e-3;

    /// Points at `xy`, in space at `z = 0`, and the plane they are on.
    fn flat(xy: &[(f64, f64)]) -> (Points, Surface) {
        let mut s = Points::default();
        for &(x, y) in xy {
            s.push(Point2::new(x, y), Point3::new(x, y, 0.0), None, false);
            s.xy.push(Point2::new(x, y));
        }
        (s, Surface::Plane(Plane::new(Frame::WORLD)))
    }

    /// A sharp triangle `0 1 2` whose circumcentre, `(5, -4)`, lies in its neighbour `0 1 3`,
    /// with `4` across a side of that one. Its longest side is 10.
    const SHARP: [(f64, f64); 5] = [
        (0.0, 0.0),
        (10.0, 0.0),
        (9.0, 1.0),
        (5.0, -12.0),
        (-8.0, -8.0),
    ];
    const TRIS: [[u32; 3]; 3] = [[0, 1, 2], [1, 0, 3], [0, 4, 3]];

    #[expect(clippy::unnecessary_wraps, reason = "the bound's own signature")]
    fn holds(_: &Corners) -> Option<Held> {
        Some(Held {
            sag: 0.0,
            leans: false,
        })
    }

    fn never(_: &Corners, _: usize, _: usize) -> bool {
        false
    }

    /// Shapes `tris` of `s` on `on` to `min`, every triangle read as `bound` says.
    fn run(
        s: &mut Points,
        tris: &[[u32; 3]],
        on: &Surface,
        min: f64,
        chord: f64,
        bound: &dyn Fn(&Corners) -> Option<Held>,
        budget: &mut Budget,
    ) -> Result<Shaped, Halt> {
        let sh = Shaping {
            min,
            chart: &Chart::Scaled(1.0, 1.0),
            zone: 1e-6,
            chord,
            surface: on,
            held: false,
            starts: super::Starts::default(),
        };
        shape(s, tris, &sh, &reader(on, bound), budget, &Stop::new())
    }

    /// Triangles on `on` read as `bound` says.
    fn reader<'a>(on: &'a Surface, bound: &'a dyn Fn(&Corners) -> Option<Held>) -> Reader<'a> {
        Reader {
            bound,
            side: &never,
            rims: false,
            zone: 1e-6,
            size: 0.0,
            surface: on,
            stored: None,
        }
    }

    /// The triangles of a shaping that ended with every triangle holding the chord.
    fn done(r: Result<Shaped, Halt>) -> Vec<[u32; 3]> {
        match r {
            Ok(Shaped::Done { tris, .. }) => tris,
            other => panic!("{other:?}"),
        }
    }

    /// The sharpest angle of `tris` in space.
    fn sharpest(s: &Points, tris: &[[u32; 3]]) -> f64 {
        tris.iter()
            .map(|t| {
                let p = t.map(|i| s.at[i as usize]);
                (0..3)
                    .map(|k| corner_angle(p, k))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Twice the area in `uv` of `tris`, each with its turn (all positive in a triangulation).
    fn areas(s: &Points, tris: &[[u32; 3]]) -> Vec<f64> {
        tris.iter()
            .map(|&[a, b, c]| super::orient(s.xy[a as usize], s.xy[b as usize], s.xy[c as usize]))
            .collect()
    }

    /// A square of side 10 with its boundary points `step` apart, as segments, and `inner`
    /// points; triangulated.
    fn square(step: usize, inner: &[(f64, f64)]) -> (Points, Surface, Vec<[u32; 3]>) {
        let mut xy = Vec::new();
        let n = 10 / step;
        for k in 0..n {
            xy.push(((k * step) as f64, 0.0));
        }
        for k in 0..n {
            xy.push((10.0, (k * step) as f64));
        }
        for k in 0..n {
            xy.push((10.0 - (k * step) as f64, 10.0));
        }
        for k in 0..n {
            xy.push((0.0, 10.0 - (k * step) as f64));
        }
        let b = xy.len();
        xy.extend_from_slice(inner);
        let (mut s, on) = flat(&xy);
        for k in 0..b {
            let k = k as u32;
            s.segments.push([k, (k + 1) % b as u32]);
        }
        let tris = crate::cdt::triangulate(&s.xy, &s.segments, &mut Budget::unlimited()).unwrap();
        (s, on, tris)
    }

    /// Every side of `tris` not on a segment is between two triangles that are Delaunay in
    /// space (the pin's rule, within its margin).
    fn delaunay_in_space(s: &Points, tris: &[[u32; 3]]) -> bool {
        let m = Mesh::new(s, tris, |_| false).unwrap();
        m.sides.iter().all(|(&e, ts)| {
            if m.kept(e) || ts[1] == super::NONE {
                return true;
            }
            let (ta, tb) = (m.tris[ts[0] as usize], m.tris[ts[1] as usize]);
            let c = ta.into_iter().find(|&v| v != e.0 && v != e.1).unwrap();
            let d = tb.into_iter().find(|&v| v != e.0 && v != e.1).unwrap();
            let at = |k: u32| s.at[k as usize];
            !past_half_turn([at(c), at(e.0), at(e.1)], [at(d), at(e.1), at(e.0)])
        })
    }

    /// The sine-of-the-sum test agrees with the pin's sum of arctangents, from both angles
    /// near nothing to both near half a turn, except within a rounding of the margin.
    #[test]
    fn past_half_turn_is_the_pins_sum_of_angles() {
        let corner = |a: f64, r: f64| {
            let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
            [
                Point3::ORIGIN,
                Point3::new(r, 0.0, 0.0),
                Point3::new(c, s, 0.5 * s),
            ]
        };
        let pi = core::f64::consts::PI;
        let n = 97;
        for i in 0..=n {
            for j in 0..=n {
                let (a, b) = (
                    pi * f64::from(i) / f64::from(n),
                    pi * f64::from(j) / f64::from(n),
                );
                let (p, q) = (corner(a, 2.0), corner(b, 0.5));
                let sum = corner_angle(p, 0) + corner_angle(q, 0);
                let pin = sum > pi * (1.0 + FLIP_MARGIN);
                if (sum - pi).abs() > 1e-9 && sum.is_finite() {
                    assert_eq!(past_half_turn(p, q), pin, "{a} {b}");
                }
            }
        }
    }

    /// A square in `uv` that is a flat rhombus in space, cut along its long diagonal: the corners
    /// facing that side see it at 254 degrees together, so it is flipped to the short one (the
    /// pin's `Mesh::flip`), unless it is a boundary segment, one triangle is a fan's, or a
    /// triangle on the short one would miss the chord that both on the long one hold, on a face
    /// held to it (PF11286).
    #[test]
    fn a_side_not_delaunay_in_space_is_flipped_unless_kept() {
        for (kept, fan, off) in [
            (false, false, false),
            (true, false, false),
            (false, true, false),
            (false, false, true),
        ] {
            let (mut s, on) = flat(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
            s.at = vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, -1.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
            ];
            if kept {
                s.segments.push([0, 2]);
            }
            let mut m = Mesh::new(&s, &[[0, 1, 2], [0, 2, 3]], |t| fan && t == [0, 2, 3]).unwrap();
            if off {
                m.twin = Some(super::twins(&s));
            }
            let budget = &mut Budget::unlimited();
            // The short diagonal's triangles are those with a corner at each end of it.
            let bound = |c: &Corners| {
                let short = [1.0, -1.0].iter().all(|&y| c.at.iter().any(|p| p.y == y));
                if off && short { None } else { holds(c) }
            };
            let read = &reader(&on, &bound);
            let changed = m
                .flip(
                    &s,
                    vec![key(0, 2)],
                    8,
                    (read, &mut None),
                    budget,
                    &Stop::new(),
                )
                .unwrap();
            let stays = kept || fan || off;
            let want = if stays {
                [[0, 1, 2], [0, 2, 3]]
            } else {
                [[2, 3, 1], [3, 0, 1]]
            };
            assert_eq!(m.tris, want, "{kept} {fan} {off}");
            assert_eq!(changed.len(), if stays { 0 } else { 2 });
            // The one turned down for the chord is paid for as well.
            assert_eq!(budget.used(), u64::from(!(kept || fan)));
        }
    }

    /// The walk goes through every triangle between, lands on a side it ends on, and stops past
    /// the side it leaves the face by, or past a kept side: a unit a step.
    #[test]
    fn the_walk_lands_where_the_point_is() {
        let xy: Vec<_> = (0..10)
            .map(|i| (f64::from(i / 2), f64::from(i % 2)))
            .collect();
        let tris: Vec<[u32; 3]> = (0..8)
            .map(|i| {
                if i % 2 == 0 {
                    [i, i + 2, i + 1]
                } else {
                    [i, i + 1, i + 2]
                }
            })
            .collect();
        let (mut s, _) = flat(&xy);
        for (to, want, steps) in [
            ((0.2, 0.4), Located::Inside(0), 1),
            ((2.2, 0.5), Located::Inside(4), 5),
            ((3.9, 0.6), Located::Inside(7), 8),
            ((1.0, 0.5), Located::OnSide(1, 2, 3), 2),
            ((9.0, 0.6), Located::Beyond(8, 9), 8),
        ] {
            let m = Mesh::new(&s, &tris, |_| false).unwrap();
            let budget = &mut Budget::unlimited();
            let got = m.locate(&s, 0, Point2::new(to.0, to.1), budget).unwrap();
            assert_eq!(got, want, "{to:?}");
            assert_eq!(budget.used(), steps, "{to:?}");
        }
        // A kept side stops the walk.
        s.segments.push([4, 5]);
        let m = Mesh::new(&s, &tris, |_| false).unwrap();
        let got = m.locate(&s, 0, Point2::new(3.5, 0.5), &mut Budget::unlimited());
        assert_eq!(got, Ok(Located::Beyond(4, 5)));
    }

    /// A point inside a triangle makes three, one on a side between two makes four; a fan's
    /// parts are fans; the sides facing the point are given to flip.
    #[test]
    fn a_point_is_put_in_place() {
        let (s, _) = flat(&SHARP);
        let mut m = Mesh::new(&s, &TRIS, |t| t == [0, 4, 3]).unwrap();
        let (made, facing) = m.insert(Located::Inside(1), 5, false).unwrap().unwrap();
        assert_eq!(made, vec![1, 3, 4]);
        assert_eq!(facing, vec![key(1, 0), key(0, 3), key(3, 1)]);
        assert_eq!(&m.tris[1..], &[[1, 0, 5], [0, 4, 3], [0, 3, 5], [3, 1, 5]]);
        let (made, facing) = m
            .insert(Located::OnSide(2, 0, 4), 6, false)
            .unwrap()
            .unwrap();
        assert_eq!((made, facing), (vec![2, 5], vec![key(4, 3), key(3, 0)]));
        assert_eq!(m.frozen, [false, false, true, false, false, true]);
        // A kept side takes no point unless asked.
        let (mut s, _) = flat(&SHARP);
        s.segments.push([1, 0]);
        let mut m = Mesh::new(&s, &TRIS, |_| false).unwrap();
        assert_eq!(m.insert(Located::OnSide(0, 0, 1), 5, false), Ok(None));
        let (made, _) = m
            .insert(Located::OnSide(0, 0, 1), 5, true)
            .unwrap()
            .unwrap();
        assert_eq!(made, vec![0, 3, 1, 4]);
    }

    /// The corners of the triangle a point lands in and of those across its sides crowd it, and
    /// none farther (the pin's crowd rule).
    #[test]
    fn a_point_is_crowded_by_corners_around_where_it_lands() {
        let (s, _) = flat(&SHARP);
        let m = Mesh::new(&s, &TRIS, |_| false).unwrap();
        // `(9, 2)` is 1 from corner 2 (of triangle 0) and sqrt(5) from corner 1.
        let p = Point3::new(9.0, 2.0, 0.0);
        assert_eq!(m.crowds(&s, 1, p, 1.5), Ok(true));
        assert_eq!(m.crowds(&s, 2, p, 1.5), Ok(false));
        assert_eq!(m.crowds(&s, 2, p, sqrt(5.0) * (1.0 + 1e-9)), Ok(true));
        assert_eq!(m.crowds(&s, 2, p, sqrt(5.0) * (1.0 - 1e-9)), Ok(false));
    }

    /// A sharp triangle of area 5 gets its point while the floor, `(1e-3 chord)^2`, is under
    /// that, and none (named Floor) from where it reaches it (the pin's `floor`, #15446).
    #[test]
    fn a_triangle_within_the_floor_gets_no_point() {
        let at = sqrt(5.0) / FLOOR;
        for (chord, add) in [(at * (1.0 - 1e-9), true), (at * (1.0 + 1e-9), false)] {
            let (mut s, on) = flat(&SHARP);
            let tris = done(run(
                &mut s,
                &TRIS,
                &on,
                0.15,
                chord,
                &holds,
                &mut Budget::unlimited(),
            ));
            assert_eq!(s.uv.len() > SHARP.len(), add, "{chord}");
            assert_eq!(tris.len() > TRIS.len(), add, "{chord}");
            assert!(s.splits.is_empty(), "{chord}");
            assert_eq!(s.limits.contains(&ShapeLimit::Floor), !add, "{chord}");
        }
    }

    /// A sharp triangle's circumcentre past its side `0 1`: as a crease's side that side is
    /// halved in the face (a point at its middle, on the crease), as an edge's segment it is
    /// asked of the edges, and no point is placed.
    #[test]
    fn a_crease_side_a_point_would_cut_is_halved_in_the_face() {
        for crease in [true, false] {
            let (mut s, on) = flat(&SHARP);
            s.segments.push([0, 1]);
            if crease {
                s.creases.push([1, 0]);
            } else {
                s.mesh[0] = Some(7);
                s.mesh[1] = Some(3);
            }
            let r = run(
                &mut s,
                &TRIS,
                &on,
                0.15,
                CHORD,
                &holds,
                &mut Budget::unlimited(),
            );
            let tris = done(r);
            let asked: Vec<_> = s.splits.iter().map(|x| x.ends).collect();
            if crease {
                assert!(asked.is_empty());
                assert_eq!(s.uv.get(5), Some(&Point2::new(5.0, 0.0)));
                assert!(s.creases.len() >= 2, "{:?}", s.creases);
                assert!(s.creases.contains(&[1, 5]) || s.creases.iter().any(|c| c[1] == 5));
                assert!(areas(&s, &tris).iter().all(|&a| a > 0.0));
            } else {
                assert_eq!(asked, vec![[3, 7]]);
                assert_eq!((s.uv.len(), tris.len()), (SHARP.len(), TRIS.len()));
            }
        }
    }

    /// A square with two inner points close together: shaped, every triangle keeps the angle
    /// or the face names why, the triangles still cover the square with their turns kept, the
    /// sides off the boundary are Delaunay in space, and the same input is the same mesh.
    #[test]
    fn a_square_with_a_close_pair_is_shaped_in_place() {
        let min = 25f64.to_radians();
        let inner = [(5.0, 5.0), (5.05, 5.4), (2.0, 7.0), (8.0, 3.0)];
        let (mut s, on, tris) = square(2, &inner);
        let out = done(run(
            &mut s,
            &tris,
            &on,
            min,
            CHORD,
            &holds,
            &mut Budget::unlimited(),
        ));
        assert!(sharpest(&s, &tris) < min);
        assert!(
            sharpest(&s, &out) >= min || !s.limits.is_empty(),
            "{:?}",
            s.limits
        );
        let a = areas(&s, &out);
        assert!(a.iter().all(|&x| x > 0.0));
        let total: f64 = a.iter().sum();
        assert!((total - 200.0).abs() < 1e-9, "{total}");
        assert!(delaunay_in_space(&s, &out));
        let (mut again, on, tris) = square(2, &inner);
        let twice = done(run(
            &mut again,
            &tris,
            &on,
            min,
            CHORD,
            &holds,
            &mut Budget::unlimited(),
        ));
        assert_eq!((out, s.uv), (twice, again.uv));
    }

    /// A triangle whose chord fails (here every one with a side longer than 1 and a corner
    /// within 3 of the middle, so no point is near the boundary) gets its circumcentre until
    /// every one holds; the triangles still cover the face.
    #[test]
    fn a_triangle_off_the_chord_takes_its_circumcentre() {
        let middle = Point3::new(5.0, 5.0, 0.0);
        let short = |c: &Corners| {
            let [a, b, d] = c.at;
            let longest = (b - a).length().max((d - b).length()).max((a - d).length());
            let near = c.at.iter().any(|&p| (p - middle).length() < 3.0);
            (longest <= 1.0 || !near).then_some(Held {
                sag: if near { longest } else { 0.0 },
                leans: false,
            })
        };
        let (mut s, on, tris) = square(2, &[(5.0, 5.0)]);
        let r = run(
            &mut s,
            &tris,
            &on,
            0.0,
            CHORD,
            &short,
            &mut Budget::unlimited(),
        );
        let Ok(Shaped::Done {
            tris: out, worst, ..
        }) = r
        else {
            panic!("{r:?} {:?} {:?}", s.limits, s.splits);
        };
        assert!(worst <= 1.0 && worst > 0.5, "{worst}");
        assert!(s.uv.len() > 30, "{}", s.uv.len());
        let total: f64 = areas(&s, &out).iter().sum();
        assert!((total - 200.0).abs() < 1e-9, "{total}");
        assert!(delaunay_in_space(&s, &out));
    }

    /// A triangle left off the chord (its point would land outside the face, no segment to cut)
    /// leaves the face short: the caller keeps the triangulation it started from.
    #[test]
    fn a_triangle_left_off_the_chord_is_short() {
        let never_holds = |_: &Corners| None;
        let (mut s, on) = flat(&SHARP[..3]);
        let r = run(
            &mut s,
            &TRIS[..1],
            &on,
            0.0,
            CHORD,
            &never_holds,
            &mut Budget::unlimited(),
        );
        assert!(matches!(r, Ok(Shaped::Short)), "{r:?}");
    }

    /// The queue charges a unit for every triangle taken, step walked and flip: a budget too
    /// small ends it exhausted.
    #[test]
    fn shaping_is_bounded_by_the_budget() {
        let min = 25f64.to_radians();
        let inner = [(5.0, 5.0), (5.05, 5.4)];
        let (mut s, on, tris) = square(2, &inner);
        let all = &mut Budget::unlimited();
        done(run(&mut s, &tris, &on, min, CHORD, &holds, all));
        let used = all.used();
        assert!(used > tris.len() as u64);
        let (mut s, on, tris) = square(2, &inner);
        let r = run(
            &mut s,
            &tris,
            &on,
            min,
            CHORD,
            &holds,
            &mut Budget::new(used - 1),
        );
        assert!(matches!(r, Err(Halt::Cdt(CdtError::Exhausted(_)))), "{r:?}");
    }

    /// Points may descend as many as bisections of the longest side bring a triangle's diameter
    /// under two chords: from a side of 15 at a chord of 0.5, `2 log2(15 sqrt(3)) = 9.4`, so the
    /// tenth is the last. None for a side far under the chord or without a chord (PF11286).
    #[test]
    fn the_descent_allowed_is_the_bisections_down_to_the_chord() {
        let far = f64::INFINITY;
        for (longest, chord, most) in [
            (15.0, 0.5, 10),
            (48.0, 0.5, 13),
            (0.85, 0.06, 8),
            (30.0, 30.0, 0),
            (30.0, far, 0),
            (30.0, 0.0, 0),
            (far, 0.5, 0),
        ] {
            assert_eq!(
                super::most_descent(longest, chord),
                most,
                "{longest} {chord}"
            );
        }
    }

    /// The point shaping adds for a thin triangle is the closest point of the surface to its
    /// circumcentre (the pin's `project`): on a cylinder of radius 10 (its `u` the arc length)
    /// the circumcentre `(14, 0, 5)` is 4 off it, and its closest point is `u = 0`, `v = 5`
    /// from any guess near it, on the same turn the guess is (a turn on stays a turn on), and
    /// none where the point found is farther than the reach. Each step is a unit of the budget.
    #[test]
    fn the_circumcentre_is_projected_onto_the_surface() {
        let frame = Frame::WORLD;
        let cylinder = Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let on = Surface::Cylinder(cylinder);
        let sh = Shaping {
            min: 0.4,
            chart: &Chart::Scaled(1.0, 1.0),
            zone: 1e-9,
            chord: 0.1,
            surface: &on,
            held: false,
            starts: super::Starts::default(),
        };
        let centre = Point3::new(14.0, 0.0, 5.0);
        let tau = 10.0 * core::f64::consts::TAU;
        for turn in [0.0, tau, -tau] {
            let budget = &mut Budget::unlimited();
            let q = foot(&sh, centre, Point2::new(turn + 4.0, 4.0), 6.0, budget)
                .unwrap()
                .unwrap();
            assert!(
                (q.x - turn).abs() < 1e-7 && (q.y - 5.0).abs() < 1e-7,
                "{turn}: {q:?}"
            );
            assert!(budget.used() > 0);
        }
        let none = foot(
            &sh,
            centre,
            Point2::new(4.0, 4.0),
            3.9,
            &mut Budget::unlimited(),
        );
        // Beyond the reach from the guess, and the cylinder unbounded along its axis: no grid
        // to search (the pin's `None`), and no search marked.
        assert_eq!(none, Ok(None));
        assert!(!sh.starts.searched());
        let spent = foot(&sh, centre, Point2::new(4.0, 4.0), 6.0, &mut Budget::new(0));
        assert!(
            matches!(spent, Err(Halt::Cdt(CdtError::Exhausted(_)))),
            "{spent:?}"
        );
    }

    /// A hairpin sheet, degree 1 along `u` (x from 0 to 4 at z = 0, up to z = 1, back to x = 0)
    /// and straight along `v` (y from 0 to 1): two sheets a unit apart, as two turns of a
    /// thread lie, and the shaping over it.
    fn hairpin() -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for (x, z) in [(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (0.0, 1.0)] {
            for y in [0.0, 1.0] {
                pts.push([x, y, z]);
            }
        }
        let net = Net::new(4, 2, pts).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(ku, kv, net, None).unwrap(),
        ))
    }

    /// The pin's `projects_points_back_to_their_parameters` and its grid (`project_with`,
    /// `starts_along`): where Gauss-Newton from the guess ends on the wrong sheet (a local
    /// closest point a unit away, beyond the reach), the grid's nearest starts find the point on
    /// its own sheet, and the search is marked sampled ([`Owed::UvGridStart`](scx_num::cert::Owed::UvGridStart)); from a guess on
    /// the right sheet nothing is searched and the point is the same; off the surface by more
    /// than the reach, no point, the search still marked (it ran). The grid is made once.
    #[test]
    fn a_guess_on_the_wrong_sheet_is_searched_from_the_grid() {
        let on = hairpin();
        let sh = Shaping {
            min: 0.4,
            chart: &Chart::Scaled(1.0, 1.0),
            zone: 1e-12,
            chord: 0.01,
            surface: &on,
            held: false,
            starts: super::Starts::default(),
        };
        // On the upper sheet at x = 1: u = 2/3 + 3/12.
        let centre = Point3::new(1.0, 0.5, 1.0);
        let want = Point2::new(2.0 / 3.0 + 0.25, 0.5);
        let budget = &mut Budget::unlimited();
        let q = foot(&sh, centre, Point2::new(0.9, 0.4), 0.1, budget)
            .unwrap()
            .unwrap();
        assert!(!sh.starts.searched(), "no grid made where the guess holds");
        assert!((q - want).length() < 1e-9, "{q:?}");
        // From the lower sheet below it: Gauss-Newton stays there, a unit away.
        let q = foot(&sh, centre, Point2::new(1.0 / 12.0, 0.5), 0.1, budget)
            .unwrap()
            .unwrap();
        assert!(sh.starts.searched());
        assert!((q - want).length() < 1e-9, "{q:?}");
        let made = sh.starts.0.get().map(Vec::len).unwrap();
        assert!(made > 0 && made <= super::MAX_STARTS);
        // Off the surface by more than the reach: none, searched (the grid is not made again).
        let off = foot(
            &sh,
            Point3::new(1.0, 0.5, 3.0),
            Point2::new(1.0 / 12.0, 0.5),
            0.1,
            budget,
        )
        .unwrap();
        assert_eq!(off, None);
        assert_eq!(sh.starts.0.get().map(Vec::len), Some(made));
    }

    /// The pin's `starts_along`: even starts across the range, and each knot span's start and
    /// two points inside it, sorted, once each; and its `unwrap` (the pin's
    /// `unwraps_across_the_period`): a parameter moved by whole periods to within half a period
    /// of the one it is near, along a closed direction only.
    #[test]
    fn starts_lie_on_every_span_and_unwrap_moves_by_periods() {
        let plain = super::starts_along(None, (0.0, 1.0));
        assert_eq!(plain.len(), super::EVEN_STARTS + 1);
        let knots = [0.0, 0.0, 0.1, 0.1, 1.0, 1.0];
        let spans = super::starts_along(Some(&knots), (0.0, 1.0));
        for x in [0.025, 0.075, 0.1, 0.325, 0.775] {
            assert!(
                spans.iter().any(|s| (s - x).abs() < 1e-15),
                "{x}: {spans:?}"
            );
        }
        assert!(spans.windows(2).all(|w| w[0] < w[1]));
        let tau = core::f64::consts::TAU;
        let closed = scx_num::domain::ParamDomain::TURN;
        assert!((super::unwrap(0.1, tau - 0.1, closed) - (tau + 0.1)).abs() < 1e-12);
        assert_eq!(
            super::unwrap(0.1, 6.0, scx_num::domain::ParamDomain::Unbounded),
            0.1
        );
    }

    /// Two sides on two edges meeting at a vertex make a sliver (left as it is, not cut toward
    /// its width) only where one of them is a whole edge, vertex to vertex, shorter than the
    /// chord; an ear of one curve (its corner no vertex), a short piece of a longer edge, an edge
    /// as long as the chord and a triangle with a point off the loops are cut. A triangle with
    /// one side on an edge is a sliver whatever its sides.
    #[test]
    fn two_edge_sides_at_a_vertex_are_a_sliver_only_across_a_whole_short_edge() {
        let at = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.5, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let sides = |vertex: [bool; 4], looped: [bool; 4], edges: &[(u32, u32)]| EdgeSides {
            sides: edges.to_vec(),
            on_loop: looped.to_vec(),
            vertex: vertex.to_vec(),
        };
        let both = [(0, 1), (0, 2)];
        let all = [true; 4];
        // corner 0 a vertex, 0 1 a whole edge of 0.5, under the chord 1: a sliver
        let whole = sides([true, true, false, false], all, &both);
        assert!(whole.sliver([0, 1, 2], &at, 1.0));
        // the same edge a piece of a longer one (its end no vertex): cut
        let piece = sides([true, false, false, false], all, &both);
        assert!(!piece.sliver([0, 1, 2], &at, 1.0));
        // the corner no vertex: an ear of one curve, cut
        let ear = sides([false, true, false, false], all, &both);
        assert!(!ear.sliver([0, 1, 2], &at, 1.0));
        // a whole edge as long as the chord: cut (0 3 is 1 long, the chord 1)
        let long = sides([true, false, false, true], all, &[(0, 2), (0, 3)]);
        assert!(!long.sliver([0, 3, 2], &at, 1.0));
        // only the far side short and whole: the rule reads either side of the corner
        let far = sides([true, false, true, false], all, &[(0, 1), (0, 2)]);
        assert!(!far.sliver([0, 1, 2], &at, 0.4));
        // one side on an edge, or none: a sliver; a point off the loops: not
        let one = sides([true; 4], all, &[(0, 1)]);
        assert!(one.sliver([0, 1, 2], &at, 1.0));
        let off = sides([true; 4], [true, true, false, true], &[(0, 1)]);
        assert!(!off.sliver([0, 1, 2], &at, 1.0));
    }

    /// The walk gives up after [`WALK_STEPS`] triangles, with the budget charged for each: a
    /// point 4,091 triangles along a strip is found, one past the limit is lost.
    #[test]
    fn a_walk_past_the_step_limit_is_lost() {
        let n = WALK_STEPS + 110;
        let xy: Vec<_> = (0..n)
            .map(|i| {
                (
                    f64::from(u32::try_from(i / 2).unwrap()),
                    f64::from(u32::try_from(i % 2).unwrap()),
                )
            })
            .collect();
        let tris: Vec<[u32; 3]> = (0..n - 2)
            .map(|i| {
                let i = u32::try_from(i).unwrap();
                if i % 2 == 0 {
                    [i, i + 2, i + 1]
                } else {
                    [i, i + 1, i + 2]
                }
            })
            .collect();
        let (s, _) = flat(&xy);
        let m = Mesh::new(&s, &tris, |_| false).unwrap();
        // triangle `i` (even) holds `(i / 2 + 0.2, 0.3)`: the walk reaches it in `i + 1` steps
        let at = |i: usize| Point2::new(f64::from(u32::try_from(i / 2).unwrap()) + 0.2, 0.3);
        let last = WALK_STEPS - 1 - (WALK_STEPS - 1) % 2;
        let budget = &mut Budget::unlimited();
        let got = m.locate(&s, 0, at(last - 2), budget).unwrap();
        assert_eq!(got, Located::Inside(u32::try_from(last - 2).unwrap()));
        assert_eq!(budget.used(), (last - 1) as u64);
        let budget = &mut Budget::unlimited();
        let got = m.locate(&s, 0, at(last + 12), budget).unwrap();
        assert_eq!(got, Located::Lost);
        assert_eq!(budget.used(), WALK_STEPS as u64);
    }

    /// A flip pass makes no more flips than it is given: two rhombi both need their long
    /// diagonal flipped, and with one flip left only the one popped first is.
    #[test]
    fn a_flip_pass_stops_at_its_limit() {
        let rhombus = |dx: f64| {
            [
                (0.0 + dx, 0.0, 0.0),
                (2.0 + dx, -1.0, 0.0),
                (4.0 + dx, 0.0, 0.0),
                (2.0 + dx, 1.0, 0.0),
            ]
        };
        let uv = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let mut xy = uv.to_vec();
        xy.extend(uv.iter().map(|&(x, y)| (x + 5.0, y)));
        let (mut s, on) = flat(&xy);
        s.at = rhombus(0.0)
            .into_iter()
            .chain(rhombus(10.0))
            .map(|(x, y, z)| Point3::new(x, y, z))
            .collect();
        let tris = [[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]];
        for (left, flipped) in [(0, 0), (1, 2), (2, 4), (8, 4)] {
            let mut m = Mesh::new(&s, &tris, |_| false).unwrap();
            let changed = m
                .flip(
                    &s,
                    vec![key(0, 2), key(4, 6)],
                    left,
                    (&reader(&on, &holds), &mut None),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            assert_eq!(changed.len(), flipped, "{left}");
            // the side popped first (4 6) goes first
            assert_eq!(m.tris[..2] == tris[..2], left < 2, "{left}");
            assert_eq!(m.tris[2..] == tris[2..], left == 0, "{left}");
        }
    }

    /// Flips turned down for the chord are paid for before their triangles are read, and the
    /// caller's stop is seen among them: on a face held to the chord of many rhombi apart, each cut
    /// along its long diagonal and each short one missing the chord, no flip is made, so nothing
    /// later pays for the readings (PF11286).
    #[test]
    fn flips_turned_down_are_paid_for_and_stopped() {
        let n = 3 * super::STOP_EVERY;
        let (mut xy, mut at) = (Vec::new(), Vec::new());
        let (mut tris, mut sides) = (Vec::new(), Vec::new());
        for i in 0..n {
            let dx = 10.0 * f64::from(i);
            for (u, v) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                xy.push((u + dx, v));
            }
            for (x, y) in [(0.0, 0.0), (2.0, -1.0), (4.0, 0.0), (2.0, 1.0)] {
                at.push(Point3::new(x + dx, y, 0.0));
            }
            let k = 4 * i;
            tris.extend([[k, k + 1, k + 2], [k, k + 2, k + 3]]);
            sides.push(key(k, k + 2));
        }
        let (mut s, on) = flat(&xy);
        s.at = at;
        let stop = &Stop::new();
        let read = AtomicU32::new(0);
        // The pass with `grant`, stopped after `last` readings: how it ends, what it paid, and the
        // triangles read.
        let pass = |grant: u64, last: u32| {
            read.store(0, Relaxed);
            let bound = |c: &Corners| {
                if read.fetch_add(1, Relaxed) + 1 == last {
                    stop.set();
                }
                let short = [1.0, -1.0].iter().all(|&y| c.at.iter().any(|p| p.y == y));
                if short { None } else { holds(c) }
            };
            let mut m = Mesh::new(&s, &tris, |_| false).unwrap();
            m.twin = Some(super::twins(&s));
            let budget = &mut Budget::new(grant);
            let on = (&reader(&on, &bound), &mut None);
            let r = m.flip(&s, sides.clone(), usize::MAX, on, budget, stop);
            assert_eq!(m.tris, tris);
            (r, budget.used(), read.load(Relaxed))
        };
        let (r, used, all) = pass(u64::MAX, u32::MAX);
        assert_eq!(r, Ok(Vec::new()));
        assert_eq!(used, u64::from(n));
        assert!(all >= n && all <= 4 * n, "{all}");
        let (r, _, few) = pass(10, u32::MAX);
        assert!(matches!(r, Err(Halt::Cdt(CdtError::Exhausted(_)))), "{r:?}");
        assert!(few <= 40, "{few}");
        let (r, used, _) = pass(u64::MAX, 1);
        assert_eq!(r, Err(Halt::Stopped));
        assert!(used <= u64::from(super::STOP_EVERY), "{used}");
        // Set before the walk, shaping does not begin.
        let (mut s, _) = flat(&xy);
        let sh = Shaping {
            min: 25f64.to_radians(),
            chart: &Chart::Scaled(1.0, 1.0),
            zone: 1e-6,
            chord: CHORD,
            surface: &on,
            held: true,
            starts: super::Starts::default(),
        };
        let budget = &mut Budget::unlimited();
        let r = shape(&mut s, &tris, &sh, &reader(&on, &holds), budget, stop);
        assert!(matches!(r, Err(Halt::Stopped)), "{r:?}");
        assert_eq!(budget.used(), 0);
    }

    /// With the face's points already at the most a face may have, shaping adds none: the
    /// first sharp triangle ends it ([`ShapeLimit::Points`]) and the triangles stay as they
    /// were; with room for a few it adds points and names no such limit.
    #[test]
    fn shaping_stops_at_the_most_points() {
        let min = 25f64.to_radians();
        for (room, full) in [(0, true), (1000, false)] {
            let (mut s, on) = flat(&SHARP);
            for _ in SHARP.len()..MOST_POINTS - room {
                s.push(
                    Point2::new(100.0, 100.0),
                    Point3::new(100.0, 100.0, 0.0),
                    None,
                    false,
                );
                s.xy.push(Point2::new(100.0, 100.0));
            }
            let before = s.uv.len();
            let r = run(
                &mut s,
                &TRIS,
                &on,
                min,
                CHORD,
                &holds,
                &mut Budget::unlimited(),
            );
            let out = done(r);
            assert_eq!(s.limits.contains(&ShapeLimit::Points), full, "{room}");
            if full {
                assert_eq!((s.uv.len(), out.len()), (before, TRIS.len()));
            } else {
                assert!(
                    s.uv.len() > before && out.len() > TRIS.len(),
                    "{} {}",
                    s.uv.len(),
                    out.len()
                );
            }
        }
    }
}
