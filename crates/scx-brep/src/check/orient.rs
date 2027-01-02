// Written for solidcorex. Apache-2.0.
//! The orientation check: a closed shell must enclose its region (74 §100).
//!
//! A face's front is the side its natural normal `S_u x S_v` points into, and a shell is the
//! set of face sides naming it. For a closed shell `S`, the volume it encloses with its
//! normals pointing away from its own region is by the divergence theorem
//!
//! ```text
//! V(S) = 1/3 sum over its face sides of the integral of (P - c) . n_away dA,
//! ```
//!
//! `c` any point (the sum is the same whatever it is). It is positive when the region is
//! inside the shell and negative when the region is outside it. So:
//!
//! - the outside region's closed shells must each have `V < 0`;
//! - a bounded region (solid or void) whose shells are all closed must have one with `V > 0`
//!   (its outer shell; a cavity's wall in a solid region has `V < 0`).
//!
//! A body that breaks either is inside out, whatever its topology says. A shell the check
//! cannot decide (a volume the quadrature cannot separate from zero) is refused by name,
//! never guessed.
//!
//! Each face's term is `1/3 times` the integral over its uv domain `D` of `h = (S - c) .
//! (S_u x S_v)`, by Green's theorem on its loops: `integral over D of h = closed integral of
//! H dv`, `H(u, v) = integral from u_ref to u of h(s, v) ds`.
//!
//! - A plane has `h` constant, so its term is `h / 3` times the area of the loops in uv, and
//!   a line pcurve's share is exact: planar bodies cost one pass over their uses.
//! - On a turned face a meridian has a closed integral. For a cone or cylinder the error
//!   includes rounding at both heights, before the two primitives are subtracted.
//! - Any remaining integral is evaluated by a Gauss rule, panelled at the surface's breaks (arc
//!   joins, knots) and at most a quarter turn, once with 4 points and once with 6. The two
//!   agree to the rule's accuracy where the face is smooth; their difference, summed over
//!   the shell, is the error the sign has to clear (four times over).
//!
//! Not judged: a shell with a wire, a lone vertex or a face on both sides (no enclosed
//! volume), a region with such a shell, and whether the shell meets itself.

use std::collections::{BTreeMap, BTreeSet};

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::Stopped;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Hull3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, Turned};

use super::{Sel, ShellFaces, shell_faces};
use crate::boundary::{Boundary, UvSide, poles};
use crate::cells::{FaceCell, SurfaceBox};
use crate::finish::{FinishCause, OrientationCause};
use crate::id::{RegionId, ShellId};
use crate::paying::{Purse, READ_PER_UNIT, net, uses};
use crate::record::{EdgeShape, FaceRecord, FaceSide, UseGeom};
use crate::tables::Tables;

type Half = &'static [(f64, f64)];

/// A Gauss rule, by its half.
#[derive(Clone, Copy)]
struct Rule(Half);

impl Rule {
    /// The points it reads.
    const fn nodes(self) -> usize {
        2 * self.0.len()
    }
}

/// The 2-point Gauss-Legendre rule on `[-1, 1]`, as its nonnegative node and weight.
const GAUSS2: Half = &[(0.577_350_269_189_625_8, 1.0)];

/// The 4-point Gauss-Legendre rule on `[-1, 1]`, as its nonnegative nodes and weights (the
/// rule is symmetric).
const GAUSS4: Half = &[
    (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_86),
];

/// The 6-point rule, the same way.
const GAUSS6: Half = &[
    (0.238_619_186_083_196_9, 0.467_913_934_572_691),
    (0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
    (0.932_469_514_203_152_1, 0.171_324_492_379_170_35),
];

/// The 10-point rule, the same way.
const GAUSS10: Half = &[
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_87),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

/// How hard a try is: the pair of rules (the second's value is kept, their difference is its
/// error) and how finely the integrals are cut.
#[derive(Clone, Copy)]
struct Level {
    rules: [Half; 2],
    /// A multiplier on the pieces of a face's analytic arcs and net groups.
    split: usize,
    /// The most pieces a net's span run is grouped into.
    groups: usize,
    /// The pieces a smooth curve (a trim or an edge) is cut into.
    curve_parts: usize,
    /// The most of a net's knots along one direction of one integral that cut the pieces the other
    /// numbers give once more.
    knots: usize,
}

/// The tries in turn, each only where the one before could not decide a sign. The first is
/// the cheap one a body of simple faces and a clear volume passes on.
const LEVELS: [Level; 5] = [
    Level {
        rules: [GAUSS2, GAUSS4],
        split: 1,
        groups: 2,
        curve_parts: 2,
        knots: 0,
    },
    Level {
        rules: [GAUSS4, GAUSS6],
        split: 1,
        groups: 6,
        curve_parts: 8,
        knots: 0,
    },
    Level {
        rules: [GAUSS6, GAUSS10],
        split: 4,
        groups: 6,
        curve_parts: 32,
        knots: 0,
    },
    Level {
        rules: [GAUSS6, GAUSS10],
        split: 16,
        groups: 6,
        curve_parts: 128,
        knots: 0,
    },
    // Even pieces miss what a net does within a few of its hundreds of uneven spans (a thin tube
    // round a hairpin). Another estimate, not a proof: the pieces of the level before, each cut at
    // the knots inside it too, so no face is read more coarsely than there. perf: only a shell that
    // every level above leaves undecided and with a net that has such knots gets here ([`volume_of`]).
    Level {
        rules: [GAUSS6, GAUSS10],
        split: 16,
        groups: 6,
        curve_parts: 128,
        knots: 1024,
    },
];

/// A shell's volume must clear this many times its estimated error.
const SAFETY: f64 = 4.0;

/// A volume and error this small beside the cube of the shell's largest extent are zero: the
/// shell encloses nothing (the rounding of a flat body is of this order, 1e-15 of that cube
/// times a few terms).
const FLAT: f64 = 1e-12;

/// The rounding floor of a volume, relative to the sum of the faces' absolute terms.
const FLOOR: f64 = 1e-12;

/// What the quadrature says of one shell.
#[derive(Debug, Clone, Copy)]
enum Verdict {
    Positive,
    Negative,
    /// No volume, to the arithmetic's precision (a body of two coincident passes): no
    /// side to be wrong about.
    Flat,
    Unknown,
}

/// A shell's volume, its error and its verdict.
#[derive(Debug, Clone, Copy)]
struct Measured {
    volume: f64,
    error: f64,
    verdict: Verdict,
    /// Whether the volume is positive, where its size stands clear of its error and of the rounding
    /// of the numbers behind it. An estimate, as the volume is.
    leans: Option<bool>,
}

/// A value and its estimated integration and rounding error.
#[derive(Debug, Clone, Copy)]
struct Estimate {
    value: f64,
    error: f64,
}

/// What a [`Meter`] has paid to find of a face, which the face then keeps.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Found {
    Boundary,
    Extent,
    Box,
}

/// How many [`Meter::reads`] a point of a curve in closed form comes to.
const READS_A_POINT: usize = 4;

/// Who pays for the check, asked before each step. Once a step is refused none is taken: every reading
/// here gives `None`, as where it has no answer, and [`Meter::settled`] tells the two apart, before
/// anything is made of it.
///
/// perf: `PAID` is whether anybody does. Where nobody does, each question is answered when this is
/// compiled, so a finish without a budget takes the steps it takes without this.
struct Meter<'a, 'p, const PAID: bool> {
    purse: &'a mut Purse<'p>,
    /// What refused a step.
    ended: Option<FinishCause>,
    /// Entries paid for and not read yet: a unit is [`READ_PER_UNIT`] of them.
    ahead: usize,
    /// What was paid for of which record. The first reading pays what finding it takes, whether or not
    /// the face kept it from before, so what the check comes to does not depend on that.
    found: BTreeSet<(usize, Found)>,
}

impl<'a, 'p, const PAID: bool> Meter<'a, 'p, PAID> {
    fn new(purse: &'a mut Purse<'p>) -> Self {
        Self {
            purse,
            ended: None,
            ahead: 0,
            found: BTreeSet::new(),
        }
    }

    /// The cause that ended the readings, if one did.
    fn settled(&mut self) -> Result<(), FinishCause> {
        self.ended.take().map_or(Ok(()), Err)
    }

    /// `paid`, its error kept.
    fn kept<T>(&mut self, paid: Result<T, FinishCause>) -> Option<T> {
        paid.map_err(|e| self.ended = Some(e)).ok()
    }

    #[inline]
    fn units(&mut self, units: impl FnOnce() -> usize) -> Option<()> {
        if !PAID {
            return Some(());
        }
        if self.ended.is_some() {
            return None;
        }
        let paid = self.purse.units(units);
        self.kept(paid)
    }

    /// Pays to read `entries` of what is stored, or to take as many steps of a few sums each.
    #[inline]
    fn reads(&mut self, entries: impl FnOnce() -> usize) -> Option<()> {
        if !PAID {
            return Some(());
        }
        if self.ended.is_some() {
            return None;
        }
        let entries = entries();
        if entries > self.ahead {
            let units = (entries - self.ahead).div_ceil(READ_PER_UNIT);
            self.units(|| units)?;
            self.ahead += units.saturating_mul(READ_PER_UNIT);
        }
        self.ahead -= entries.min(self.ahead);
        Some(())
    }

    /// Pays for a pass over the uses of `rec`, one more for the face: first for its loops, before their
    /// lengths are read.
    #[inline]
    fn face(&mut self, rec: &FaceRecord) -> Option<()> {
        if !PAID {
            return Some(());
        }
        let all = uses(rec, |loops| self.reads(|| loops).ok_or(())).ok()?;
        self.reads(|| 1 + all)
    }

    /// Pays for `count` points of a curve: a unit each where it `stores` poles.
    fn points(&mut self, stores: bool, count: usize) -> Option<()> {
        if stores {
            self.units(|| count)
        } else {
            self.reads(|| READS_A_POINT * count)
        }
    }

    /// The point of `curve` at `t`, paid for first.
    #[inline]
    fn point(&mut self, curve: &Curve2, t: f64) -> Option<Point2> {
        self.points(stores(curve), 1)?;
        #[cfg(test)]
        tests::evaluate();
        Some(curve.point(t))
    }

    /// Whether `what` of `rec` is still to be paid for; never where nobody pays.
    fn first(&mut self, rec: &FaceRecord, what: Found) -> bool {
        PAID && self.found.insert((core::ptr::from_ref(rec).addr(), what))
    }

    #[inline]
    fn boundary<'r>(&mut self, rec: &'r FaceRecord) -> Option<&'r Boundary> {
        if !PAID {
            return Some(Boundary::of(rec));
        }
        if self.ended.is_some() {
            return None;
        }
        if self.first(rec, Found::Boundary) {
            let purse = &mut *self.purse;
            let paid = Boundary::of_by(rec, |n| purse.units(|| n));
            return self.kept(paid);
        }
        Some(Boundary::of(rec))
    }

    /// [`FaceRecord::uv_extent`].
    #[inline]
    fn extent(&mut self, rec: &FaceRecord) -> Option<scx_num::extent2d::Extent2d> {
        if !PAID {
            return rec.uv_extent();
        }
        self.boundary(rec)?;
        if self.first(rec, Found::Extent)
            && let Some((budget, stop)) = self.purse.both()
        {
            let paid = match rec.extent_within(budget, stop) {
                Err(CurveError::Exhausted(e)) => Err(e.into()),
                Err(CurveError::Stopped) => Err(Stopped.into()),
                found => Ok(found.ok().flatten()),
            };
            return self.kept(paid)?;
        }
        rec.uv_extent()
    }

    /// [`FaceRecord::uv_enclosure`].
    fn enclosure(&mut self, rec: &FaceRecord) -> Option<scx_num::extent2d::Extent2d> {
        self.extent(rec)?;
        rec.uv_enclosure()
    }

    /// The face's [`SurfaceBox`].
    #[inline]
    fn surface_box(&mut self, rec: &FaceRecord) -> Option<scx_num::extent3d::Extent3d> {
        if !PAID {
            return SurfaceBox::of(rec).get();
        }
        let b = self.boundary(rec)?;
        if self.first(rec, Found::Box) {
            self.reads(|| b.pieces())?;
            self.units(|| b.uv_box().map_or(0, |uv| rec.surface.box_work(uv)))?;
        }
        SurfaceBox::of(rec).get()
    }

    /// [`Boundary::side`].
    fn side(&mut self, rec: &FaceRecord, uv: Point2) -> Option<UvSide> {
        let b = self.boundary(rec)?;
        let purse = &mut *self.purse;
        let charge = &mut |n| purse.units(|| usize::try_from(n).unwrap_or(usize::MAX));
        let paid = b.side_by(rec, uv, None, charge);
        self.kept(paid)?
    }
}

/// Checks the closed shells of the regions the selected shells belong to. `purse` pays before each
/// step: a unit for each [`READ_PER_UNIT`] entries of a pass over faces, uses, knots or poles, or
/// steps of a few sums, a point in closed form being [`READS_A_POINT`] of these; what a face's boundary,
/// extent and box take to find, once a face; and for the integrals a unit for each point of a curve with
/// stored poles, for each [`JETS_A_UNIT`] points of a net (fewer past bicubic, as [`jet_reads`] says), and
/// for each point of a surface that is found from its definition.
pub(super) fn check(
    t: &Tables,
    shells: Sel<'_, ShellId>,
    purse: &mut Purse<'_>,
) -> Result<(), FinishCause> {
    if purse.both().is_some() {
        judged(t, shells, &mut Meter::<true>::new(purse))
    } else {
        judged(t, shells, &mut Meter::<false>::new(purse))
    }
}

/// [`check`] by `m`.
fn judged<const PAID: bool>(
    t: &Tables,
    shells: Sel<'_, ShellId>,
    m: &mut Meter<'_, '_, PAID>,
) -> Result<(), FinishCause> {
    let wanted = |s: ShellId| match shells {
        Sel::All => true,
        Sel::Only(list) => list.binary_search(&s).is_ok(),
    };
    if matches!(shells, Sel::Only([])) {
        return Ok(());
    }
    // perf: the tables gone through twice for the shells and for each side of each face
    m.reads(|| 2 * t.shells.slots() + 4 * t.faces.slots());
    m.settled()?;
    // The regions to judge, each with every shell it has.
    let mut regions: BTreeMap<RegionId, Vec<ShellId>> = BTreeMap::new();
    let mut named: Vec<RegionId> = Vec::new();
    for (id, shell) in t.shells.iter() {
        if wanted(id) {
            named.push(shell.region);
        }
    }
    named.sort_unstable();
    named.dedup();
    for (id, shell) in t.shells.iter() {
        if named.binary_search(&shell.region).is_ok() {
            regions.entry(shell.region).or_default().push(id);
        }
    }
    if regions.is_empty() {
        return Ok(());
    }
    let faces = shell_faces(t);
    let mut reversed = BTreeMap::new();
    for (region, ids) in regions {
        let mut measured: Vec<(ShellId, Measured)> = Vec::with_capacity(ids.len());
        let mut judged = true;
        for &id in &ids {
            let one = if let Some(one) = reversed.remove(&id) {
                one
            } else {
                let one = shell_measured(t, &faces, id, m);
                m.settled()?;
                let Some(one) = one else {
                    judged = false;
                    break;
                };
                let other = mirrored(t, &faces, id, one, m);
                m.settled()?;
                if let Some((other, reverse)) = other {
                    reversed.insert(other, reverse);
                }
                one
            };
            measured.push((id, one));
        }
        if !judged {
            continue;
        }
        let unknown =
            |e: &(ShellId, Measured)| matches!(e.1.verdict, Verdict::Unknown).then(|| undecided(e));
        if region == RegionId::OUTSIDE {
            for entry in &measured {
                match entry.1.verdict {
                    Verdict::Negative | Verdict::Flat => {}
                    Verdict::Positive => {
                        let volume = reported(t, &faces, entry, m);
                        m.settled()?;
                        return Err(FinishCause::Orientation(OrientationCause::Inward {
                            shell: entry.0,
                            region,
                            volume,
                        }));
                    }
                    Verdict::Unknown => return Err(FinishCause::Orientation(undecided(entry))),
                }
            }
        } else if !measured
            .iter()
            .any(|(_, m)| matches!(m.verdict, Verdict::Positive | Verdict::Flat))
        {
            if let Some(cause) = measured.iter().find_map(unknown) {
                return Err(FinishCause::Orientation(cause));
            }
            if let Some(entry) = measured.first() {
                let volume = reported(t, &faces, entry, m);
                m.settled()?;
                return Err(FinishCause::Orientation(OrientationCause::Inward {
                    shell: entry.0,
                    region,
                    volume,
                }));
            }
        }
    }
    Ok(())
}

/// A solid shell and the surrounding void often read exactly the same faces
/// from opposite sides. In the same order the support and extreme tests read
/// the same data and only invert the final sign. The flux sum also changes
/// sign term for term, with the same centre, error, scale and stopping rule.
/// Keep ambiguous, flat, open and partial matches on the original path.
fn mirrored<const PAID: bool>(
    t: &Tables,
    faces: &ShellFaces,
    id: ShellId,
    measured: Measured,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<(ShellId, Measured)> {
    let verdict = match measured.verdict {
        Verdict::Positive => Verdict::Negative,
        Verdict::Negative => Verdict::Positive,
        Verdict::Flat | Verdict::Unknown => return None,
    };
    let parts = faces.get(id)?;
    let &(first, side) = parts.first()?;
    let other = t.faces.get(first)?.side(side.other());
    let shell = t.shells.get(other)?;
    let opposite = faces.get(other)?;
    m.reads(|| parts.len())?;
    if other == id
        || !shell.wires.is_empty()
        || !shell.lone_vertices.is_empty()
        || parts.len() != opposite.len()
        || !parts
            .iter()
            .zip(opposite)
            .all(|(&(f, a), &(g, b))| f == g && a.other() == b)
    {
        return None;
    }
    Some((
        other,
        Measured {
            volume: -measured.volume,
            error: measured.error,
            leans: None,
            verdict,
        },
    ))
}

/// The closed shell's side, by a support plane, an extreme point or the volume (in that
/// order); `None` when the shell is not closed or a face has it on both sides.
fn shell_measured<const PAID: bool>(
    t: &Tables,
    faces: &ShellFaces,
    id: ShellId,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Measured> {
    let closed = t
        .shells
        .get(id)
        .is_some_and(|s| s.wires.is_empty() && s.lone_vertices.is_empty());
    m.reads(|| 2 * faces.get(id).map_or(0, <[_]>::len))?;
    // A face with this shell on both sides (a sheet, a dangling face) encloses
    // nothing on either side: the shell has no side to judge. Every test below
    // assumes each face separates the shell's region from another.
    let single = |parts: &&[(crate::id::FaceId, FaceSide)]| {
        parts
            .iter()
            .all(|&(f, _)| t.faces.get(f).is_some_and(|r| r.sides[0] != r.sides[1]))
    };
    let parts = faces.get(id).filter(|_| closed).filter(single)?;
    // A face in a plane the whole shell lies to one side of decides the side
    // without a volume; failing that, the volume, tried again harder where the
    // rules cannot separate it from zero.
    // A shell of planes and turned faces has its volume in closed form (but for
    // pcurves off the parameter lines): no extreme point is looked for.
    let exact = parts.iter().all(|&(f, _)| {
        t.faces
            .get(f)
            .is_some_and(|r| !matches!(r.surface, Surface::Nurbs(_) | Surface::Procedural(_)))
    });
    let tried = support(t, parts, m).or_else(|| (!exact).then(|| extreme(t, parts, m)).flatten());
    let result = tried.map(|positive| Measured {
        volume: f64::NAN,
        error: 0.0,
        leans: None,
        verdict: if positive {
            Verdict::Positive
        } else {
            Verdict::Negative
        },
    });
    let mut result = result.or_else(|| volume_of(t, parts, m))?;
    // Flat is let through whichever way the shell is turned, so it is the last word: a bar may
    // hold less than a flat shell's share of its length cubed and still have an inside. perf: only
    // a shell with no volume to speak of, or none the levels decide, pays for this.
    if matches!(result.verdict, Verdict::Flat | Verdict::Unknown) {
        let flat = matches!(result.verdict, Verdict::Flat);
        let leans = || result.leans.filter(|_| flat);
        if let Some(positive) = corner_support(t, parts, m).or_else(leans) {
            result.verdict = if positive {
                Verdict::Positive
            } else {
                Verdict::Negative
            };
        }
    }
    Some(result)
}

/// For each shell of `ids`, whether it is closed and encloses a positive volume on its
/// region's side (a solid's material shell), as the orientation check decides it:
/// `Some(false)` for a negative one, `None` when it is not closed, has no volume to the
/// arithmetic's precision, or the rules cannot decide it.
pub(crate) fn shells_enclose(t: &Tables, ids: &[ShellId]) -> Vec<Option<bool>> {
    let faces = shell_faces(t);
    let purse = &mut Purse::free();
    let m = &mut Meter::<false>::new(purse);
    ids.iter()
        .map(|&id| match shell_measured(t, &faces, id, m)?.verdict {
            Verdict::Positive => Some(true),
            Verdict::Negative => Some(false),
            Verdict::Flat | Verdict::Unknown => None,
        })
        .collect()
}

/// The volume of a measured shell, found now if the shell's side was decided without it.
fn reported<const PAID: bool>(
    t: &Tables,
    faces: &ShellFaces,
    (shell, found): &(ShellId, Measured),
    m: &mut Meter<'_, '_, PAID>,
) -> f64 {
    if found.volume.is_finite() {
        return found.volume;
    }
    faces
        .get(*shell)
        .and_then(|parts| volume_of(t, parts, m))
        .map_or(f64::NAN, |found| found.volume)
}

/// The shell's volume by the quadrature, tried at each level in turn until one decides. A level that
/// adds knots is for a shell with a net that has some to add: any other would be read as before.
fn volume_of<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Measured> {
    let mut result = None;
    for &level in &LEVELS {
        if level.knots > 0 {
            let mut more = |face| Some(Net::new(&t.faces.get(face)?.surface, m)?.has_more_knots());
            if !parts.iter().any(|&(face, _)| more(face) == Some(true)) {
                break;
            }
        }
        let found = measure(t, parts, level, m)?;
        let decided = !matches!(found.verdict, Verdict::Unknown);
        result = Some(found);
        if decided {
            break;
        }
    }
    result
}

const BATCH_POINTS: usize = 64;

/// A single directed remainder for the projections of a net. This encloses
/// the same Cartesian interval hull of both representations of a control
/// point (stored p and h/w). A sign the rounding `allowed` of the net's `size` leaves open takes
/// the pointwise walk.
fn net_height(
    w: &scx_nurbs_surface::NurbsSurface<3>,
    n: [Ivl; 3],
    k: Ivl,
    size: f64,
) -> Option<Ivl> {
    let points = w.points().points();
    if points.len() < BATCH_POINTS || !k.is_finite() || n.iter().any(|a| !a.is_finite()) {
        return None;
    }
    let one = Ivl::from;
    let axis = n.map(Ivl::mid);
    let offset = k.mid();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut mag = [0f64; 3];
    for p in points {
        for (bound, &x) in mag.iter_mut().zip(p) {
            *bound = bound.max(x.abs());
        }
        let v = axis[0] * p[0] + axis[1] * p[1] + axis[2] * p[2] - offset;
        if !v.is_finite() {
            return None;
        }
        lo = lo.min(v);
        hi = hi.max(v);
    }
    // A product and at most three sums on each term. Include
    // subnormal rounding in addition to the relative-error bound.
    let gamma = one(gamma(8));
    let floor = one(1e-300);
    let mut err = one((k - one(offset)).mag()) + one(offset.abs()) * gamma + floor;
    for ((m, normal), a) in mag.into_iter().zip(n).zip(axis) {
        err = err + one(m) * (one((normal - one(a)).mag()) + one(a.abs()) * gamma);
    }
    if let Some(weights) = w.weights() {
        let weights = weights.points();
        let weighted = w.weighted_points()?.points();
        if weighted.len() != points.len() || weights.len() != points.len() {
            return None;
        }
        let mut min_w = f64::INFINITY;
        let mut max_w = 0f64;
        let mut delta = [0f64; 3];
        for ((p, h), &v) in points.iter().zip(weighted).zip(weights) {
            if !(v > 0. && v.is_finite()) {
                return None;
            }
            min_w = min_w.min(v);
            max_w = max_w.max(v);
            for ((bound, &x), &y) in delta.iter_mut().zip(p).zip(h) {
                let d = (x * v - y).abs();
                if !d.is_finite() {
                    return None;
                }
                *bound = bound.max(d);
            }
        }
        // |p*w - h| <= |fl(fl(p*w)-h)| (1+2 eps) + eps |p| w + floor.
        for ((error, m), normal) in delta.into_iter().zip(mag).zip(n) {
            let mismatch = one(error) * (one(1.) + gamma) + gamma * one(m) * one(max_w) + floor;
            err = err + one(normal.mag()) * mismatch / one(min_w);
        }
    }
    let slack = allowed(size);
    if !err.is_finite() || err.hi.partial_cmp(&slack) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let h = Ivl::new(lo, hi) + Ivl::new(-err.hi, err.hi);
    // Borderline planes are decided with the full interval arithmetic.
    if !h.is_finite() || h.lo < -slack && h.hi > slack {
        return None;
    }
    Some(h)
}

/// Try the plane against the convex hulls before replacing each face by
/// a world-axis box. The two projections of a turned, tangent surface
/// may differ considerably. A chart outside its knot rectangle must keep
/// the usual continuation-aware path. A bound on the untrimmed net does
/// not witness a point of the trim, so require a whole second face to
/// be strictly apart, on the same side as the other hulls.
///
/// A hull may pass the plane by the rounding of its own numbers and the plane's ([`allowed`]), as
/// in [`support`], and by no more: a face apart on one side says nothing of a thin lip on the other.
fn projected_side<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    plane: &scx_surface::Plane,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<f64> {
    use scx_num::interval::Ivl;
    m.reads(|| parts.len())?;
    // A small polynomial net already has a cheap control hull in
    // face_range. Reserve the interval walk for rational nets or
    // nets large enough to use the batched error bound.
    if !parts.iter().any(|&(id, _)| {
        t.faces.get(id).is_some_and(|r| {
            matches!(&r.surface, Surface::Nurbs(w) if w.weights().is_some() || w.points().points().len() >= BATCH_POINTS)
        })
    }) {
        return None;
    }
    let (o, x, y) = plane_axes(plane);
    let point = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let zero = point(o);
    let k = o.dot(x.cross(y));
    let (a, b) = (point(x), point(y));
    let n = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let dot = |v: [Ivl; 3]| v[0] * n[0] + v[1] * n[1] + v[2] * n[2];
    let relative = |v: [Ivl; 3]| dot([v[0] - zero[0], v[1] - zero[1], v[2] - zero[2]]);
    if !k.is_finite() {
        return None;
    }
    let axis = x.cross(y);
    let own = terms(o, axis);
    // Whether a hull passes the plane in front and behind, each by its own numbers' rounding, so
    // the faces' order has no say.
    let (mut front, mut behind) = (false, false);
    let (mut low, mut high, mut least_hi, mut greatest_lo) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    let mut charts = BTreeMap::new();
    for &(id, _) in parts {
        let rec = t.faces.get(id)?;
        m.face(rec)?;
        let (h, size) = match &rec.surface {
            Surface::Plane(p) => {
                let uv = closed_box(rec, m).or_else(|| m.boundary(rec)?.uv_box())?;
                let (min, max) = (uv.min(), uv.max());
                let (q, u, v) = plane_axes(p);
                let h = relative(point(q))
                    + Ivl::new(min.x, max.x) * dot(point(u))
                    + Ivl::new(min.y, max.y) * dot(point(v));
                let far = [min.x.abs().max(max.x.abs()), min.y.abs().max(max.y.abs())];
                (h, own + terms(q, axis) + far[0] + far[1])
            }
            Surface::Nurbs(w) => {
                if !contained(rec, w) {
                    let uv = m.boundary(rec)?.uv_box()?;
                    let (min, max) = (uv.min(), uv.max());
                    let d = w.domain();
                    if !(d.min().x <= min.x
                        && max.x <= d.max().x
                        && d.min().y <= min.y
                        && max.y <= d.max().y)
                    {
                        return None;
                    }
                }
                let supply = std::sync::Arc::as_ptr(w);
                let mut out: Option<Ivl> = None;
                if let Some(&known) = charts.get(&supply) {
                    known
                } else {
                    // perf: the net once for its largest coordinates, thrice for its heights
                    m.reads(|| 4 * net(&rec.surface))?;
                    let mut most = [0.0_f64; 3];
                    for p in w.points().points() {
                        for (most, x) in most.iter_mut().zip(p) {
                            *most = most.max(x.abs());
                        }
                    }
                    let size = own + terms(Vec3::new(most[0], most[1], most[2]), axis);
                    if let Some(h) = net_height(w, n, dot(zero), size) {
                        out = Some(h);
                    } else {
                        m.reads(|| 2 * net(&rec.surface))?;
                        for (i, p) in w.points().points().iter().enumerate() {
                            let mut r = p.map(Ivl::from);
                            if let Some(weights) = w.weights() {
                                let wt = weights.points().get(i)?;
                                if *wt <= 0. {
                                    return None;
                                }
                                let h = w.weighted_points()?.points().get(i)?;
                                for (bound, &value) in r.iter_mut().zip(h) {
                                    *bound = bound.hull(Ivl::from(value) / Ivl::from(*wt));
                                }
                            }
                            let height = relative(r);
                            if !height.is_finite() {
                                return None;
                            }
                            out = Some(out.map_or(height, |z| z.hull(height)));
                        }
                    }
                    let q = (out?, size);
                    charts.insert(supply, q);
                    q
                }
            }
            _ => return None,
        };
        if !h.is_finite() {
            return None;
        }
        low = low.min(h.lo);
        high = high.max(h.hi);
        let slack = allowed(size);
        front |= h.hi > slack;
        behind |= h.lo < -slack;
        if front && behind {
            return None;
        }
        least_hi = least_hi.min(h.hi);
        greatest_lo = greatest_lo.max(h.lo);
    }
    let apart = 1e3 * (1e-9 * (high - low).abs().max(k.abs()).max(1e-3));
    if !front && least_hi < -apart {
        Some(1.)
    } else if !behind && greatest_lo > apart {
        Some(-1.)
    } else {
        None
    }
}

/// Every NURBS face lies in the support's knot rectangle, up to wrapping
/// a direction for which the net has a proved period. As in
/// `boundary::within_domain`, require a witness that the loop hull actually
/// meets the rectangle. A line midpoint in the chart suffices.
/// The complement and the undecided walk both include the natural window.
/// Without a witness, take the ordinary boundary path.
fn contained(rec: &FaceRecord, w: &scx_nurbs_surface::NurbsSurface<3>) -> bool {
    use scx_num::interval::Ivl;
    let domain = w.domain();
    let (a, b) = (domain.min(), domain.max());
    let line = |start: f64, step: f64, t: Ivl| -> Ivl {
        if step == 0. {
            Ivl::from(start)
        } else if start == 0. && step == 1. {
            t
        } else if start == 0. && step == -1. {
            Ivl::new(-t.hi, -t.lo)
        } else {
            Ivl::from(start) + Ivl::from(step) * t
        }
    };
    rec.loops
        .iter()
        .flat_map(|lp| &lp.uses)
        .any(|u| match &u.geom {
            UseGeom::Pcurve {
                curve: Curve2::Line(l),
                interval: i,
            } => {
                let t = Ivl::from(i.mid());
                let (o, d) = (l.origin(), l.direction());
                let (x, y) = (line(o.x, d.x, t), line(o.y, d.y, t));
                a.x <= x.lo && x.hi <= b.x && a.y <= y.lo && y.hi <= b.y
            }
            // Point-only loops do not contribute to the boundary hull.
            UseGeom::Point(_) | UseGeom::Pcurve { .. } => false,
        })
}

/// Whether the shell's volume is positive, decided by a support plane: a planar face whose
/// plane has the whole shell on one side of it (every face's range of the distance to the
/// plane, enclosed by interval arithmetic over its region's uv extent, on one side). The
/// body then lies on that side and the face's outward direction is the other, so the sign
/// is whether the shell's normal away from its region points that way. `None` when no
/// planar face of the shell is such a plane.
///
/// A face may pass the plane by what rounding can do to the numbers read here ([`Range::size`])
/// and no more: a lip over the face, thin beside its distance from the origin but there, puts the
/// material on the face's other side. A plane passed by more is no support, and the next way
/// decides.
fn support<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    m: &mut Meter<'_, '_, PAID>,
) -> Option<bool> {
    let mut tried = 0;
    for &(face, side) in parts {
        let rec = t.faces.get(face)?;
        let Surface::Plane(plane) = &rec.surface else {
            continue;
        };
        tried += 1;
        if tried > SUPPORT_TRIES {
            break;
        }
        if let Some(outward) = projected_side(t, parts, plane, m) {
            let away = match side {
                FaceSide::Front => -1.0,
                FaceSide::Back => 1.0,
            };
            return Some(away * outward > 0.0);
        }
        let (o, x, y) = plane_axes(plane);
        let n = x.cross(y);
        let k = o.dot(n);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut size = terms(o, n);
        let mut enclosed = true;
        for &(g, _) in parts {
            let Some(range) = t.faces.get(g).and_then(|r| face_range(r, n, m)) else {
                enclosed = false;
                break;
            };
            lo = lo.min(range.lo);
            hi = hi.max(range.hi);
            size = size.max(range.size);
        }
        if !enclosed {
            continue;
        }
        let eps = allowed(size);
        let clear = 1e-6 * (hi - lo).abs().max(k.abs()).max(1e-3);
        // Below or above, and clear of being flat.
        let outward = if hi <= k + eps && lo < k - clear {
            1.0
        } else if lo >= k - eps && hi > k + clear {
            -1.0
        } else {
            continue;
        };
        // Away from the shell's region: against the natural normal on the front side.
        let away = match side {
            FaceSide::Front => -1.0,
            FaceSide::Back => 1.0,
        };
        return Some(away * outward > 0.0);
    }
    None
}

/// [`support`] for a shell whose volume says nothing: every flat face is tried, and a face with
/// straight edges is read at its corners. The box of its trims in its own chart reaches past the
/// corners where the chart is turned against them, by 1e-9 on a metre for a turn of 1e-12, and
/// then no plane of a square bar is a support. What stands clear of the plane is a corner, so the
/// shell really leaves it.
///
/// perf: a plane is given up at the first face past it both ways, so a shell of many faces pays
/// for all pairs only where most planes nearly are supports. A shell in one plane is left at once.
fn corner_support<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    m: &mut Meter<'_, '_, PAID>,
) -> Option<bool> {
    let straight = |rec: &FaceRecord| {
        matches!(rec.surface, Surface::Plane(_))
            && rec.loops.iter().flat_map(|l| &l.uses).all(|u| {
                t.edges.get(u.edge).is_some_and(|e| {
                    matches!(
                        e.shape,
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                })
            })
    };
    let mut faces = Vec::with_capacity(parts.len());
    for &(id, side) in parts {
        let rec = t.faces.get(id)?;
        m.face(rec)?;
        faces.push((rec, side, straight(rec)));
    }
    'planes: for &(own, side, _) in &faces {
        let Surface::Plane(plane) = &own.surface else {
            continue;
        };
        let (o, x, y) = plane_axes(plane);
        let n = x.cross(y);
        let k = o.dot(n);
        // Whether a face passes the plane in front and behind, each by its own numbers' rounding,
        // so the faces' order has no say.
        let (mut front, mut behind) = (false, false);
        let (mut far, mut most) = (0.0_f64, 0.0_f64);
        for &(rec, _, straight) in &faces {
            m.face(rec)?;
            let mut span = Ivl::from(0.0);
            let mut size = terms(o, n);
            for u in rec.loops.iter().flat_map(|l| &l.uses) {
                for v in t.edges.get(u.edge)?.ends {
                    let p = t.vertices.get(v)?.point.to_vec();
                    let d = (p - o).dot(n);
                    span = span.hull(Ivl::from(d));
                    size = size.max(terms(p, n));
                    if d.abs() > far.abs() {
                        far = d;
                    }
                }
            }
            if !straight {
                // A net by its points: its box is wide where the net is turned.
                let range = match rec.surface {
                    Surface::Nurbs(_) => face_bound(rec, n, m),
                    _ => face_range(rec, n, m),
                };
                let Some(range) = range else {
                    continue 'planes;
                };
                span = span.hull(Ivl::new(range.lo - k, range.hi - k));
                size = size.max(range.size);
            }
            let eps = allowed(size);
            front |= span.hi > eps;
            behind |= span.lo < -eps;
            most = most.max(eps);
            if front && behind {
                continue 'planes;
            }
        }
        if !(front || behind) {
            return None;
        }
        if far.abs() > CLEAR * most && (far > 0.0) == front {
            return Some(front == (side == FaceSide::Front));
        }
    }
    None
}

/// An estimate of the scale of a face's area, for a rounding allowance, and no bound on it: its
/// trims' box on a plane, the control net's own area, a whole turn of a cylinder or cone. `None`
/// for a kind not read here.
fn spread_area<const PAID: bool>(rec: &FaceRecord, m: &mut Meter<'_, '_, PAID>) -> Option<f64> {
    let area = |net: &scx_nurbs_surface::NurbsSurface<3>| {
        let p = net.points();
        let at = |i, j| p.get(i, j).map(|q| Vec3::new(q[0], q[1], q[2]));
        let mut sum = 0.0;
        for i in 1..p.nrows() {
            for j in 1..p.ncols() {
                let (a, b) = (at(i - 1, j - 1)?, at(i, j)?);
                let (c, d) = (at(i - 1, j)?, at(i, j - 1)?);
                sum += 0.5 * ((d - a).cross(c - a).length() + (d - b).cross(c - b).length());
            }
        }
        Some(sum)
    };
    m.reads(|| 2 * net(&rec.surface))?;
    match &rec.surface {
        Surface::Plane(_) => {
            let e = m.extent(rec)?;
            Some((e.max().x - e.min().x) * (e.max().y - e.min().y))
        }
        Surface::Nurbs(n) => area(n),
        Surface::Procedural(p) => area(p.net()),
        surface => {
            let (_, _, r, k) = wall(surface)?;
            let e = m.extent(rec)?;
            let (a, b) = (e.min().y, e.max().y);
            let radius = (r + k * a).abs().max((r + k * b).abs());
            Some(std::f64::consts::TAU * radius * (b - a) * (1.0 + k * k).sqrt())
        }
    }
}

/// Whether the shell's volume is positive, decided by an extreme point: a control point
/// `P` of a NURBS face that the surface passes through (at knots of full multiplicity in
/// both directions, inside the face's region), with `d . P` at least the upper bound of
/// `d . x` over every face of the shell, for `d` one of the six axis directions. The ray
/// `P + s d`, `s > 0`, then meets no face, so it runs in the shell's unbounded side; where
/// the surface's normal at `P` (from every side of the knots) points along `d`, that is the
/// face's front. The sign follows as for a support plane. `None` when no such point shows.
///
/// Along an axis, `d . P` is a coordinate of `P`, exact, and the net's bound is the same
/// coordinate's maximum: the test needs no slack beyond the other faces' own.
fn extreme<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    m: &mut Meter<'_, '_, PAID>,
) -> Option<bool> {
    m.reads(|| parts.len())?;
    if !parts.iter().any(|&(f, _)| {
        t.faces
            .get(f)
            .is_some_and(|r| matches!(r.surface, Surface::Nurbs(_)))
    }) {
        return None;
    }
    let axes = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y, Vec3::Z, -Vec3::Z];
    for d in axes {
        let mut top = f64::NEG_INFINITY;
        for &(g, _) in parts {
            // A net's own hull: its interpolated points reach it exactly.
            let range = t.faces.get(g).and_then(|r| match r.surface {
                Surface::Nurbs(_) => face_bound(r, d, m),
                _ => face_range(r, d, m).map(Range::padded),
            })?;
            top = top.max(range.hi);
        }
        for &(f, side) in parts {
            let rec = t.faces.get(f)?;
            let Surface::Nurbs(net) = &rec.surface else {
                continue;
            };
            m.reads(|| 1 + net.knots(ParamAxis::U).len() + net.knots(ParamAxis::V).len())?;
            // A point on the domain's edge is on the face's boundary, or across a seam
            // from it: not looked at.
            let inner = |v: Vec<(usize, f64)>| {
                let (lo, hi) = (v.first().map(|x| x.1), v.last().map(|x| x.1));
                v.into_iter()
                    .filter(|x| Some(x.1) != lo && Some(x.1) != hi)
                    .collect::<Vec<_>>()
            };
            let us = inner(interpolated(
                net.knots(ParamAxis::U),
                net.degree(ParamAxis::U),
            ));
            let vs = inner(interpolated(
                net.knots(ParamAxis::V),
                net.degree(ParamAxis::V),
            ));
            for &(i, u) in &us {
                m.reads(|| vs.len())?;
                for &(j, v) in &vs {
                    let Some(p) = net.points().get(i, j) else {
                        continue;
                    };
                    if d.x * p[0] + d.y * p[1] + d.z * p[2] < top {
                        continue;
                    }
                    if let Some(along) = normal_along(rec, Point2::new(u, v), d, m) {
                        let away = match side {
                            FaceSide::Front => -1.0,
                            FaceSide::Back => 1.0,
                        };
                        return Some(away * along > 0.0);
                    }
                }
            }
        }
    }
    None
}

/// The control point indices a NURBS direction passes through, with their parameters: the
/// clamped ends and each inner knot of multiplicity exactly the degree.
fn interpolated(knots: &[f64], degree: usize) -> Vec<(usize, f64)> {
    let mut out = Vec::new();
    let Some(count) = knots.len().checked_sub(degree + 1) else {
        return out;
    };
    let (Some(&first), Some(&start), Some(&end), Some(&last)) = (
        knots.first(),
        knots.get(degree),
        knots.get(count),
        knots.last(),
    ) else {
        return out;
    };
    if first == start {
        out.push((0, start));
    }
    let mut a = degree + 1;
    while a < count {
        let k = knots.get(a).copied().unwrap_or(f64::NAN);
        let run = knots
            .get(a..count)
            .map_or(0, |r| r.iter().take_while(|&&x| x == k).count());
        if run == degree && a >= 1 {
            out.push((a - 1, k));
        }
        a += run.max(1);
    }
    if end == last && count >= 1 {
        out.push((count - 1, end));
    }
    out
}

/// `+1` or `-1` as the face's natural normal at `uv` points along `d` or against it, from
/// every side of the knots there, each within 60 degrees of `d`; `None` otherwise, or when
/// `uv` is not certainly inside the face's region.
fn normal_along<const PAID: bool>(
    rec: &FaceRecord,
    uv: Point2,
    d: Vec3,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<f64> {
    m.units(|| 4)?;
    let mut sign = 0.0;
    for side in [
        [Approach::Above, Approach::Above],
        [Approach::Above, Approach::Below],
        [Approach::Below, Approach::Above],
        [Approach::Below, Approach::Below],
    ] {
        let jet = rec.surface.jet::<1>(uv, side);
        let n = jet.get(1, 0)?.cross(jet.get(0, 1)?);
        let along = n.dot(d) / (n.length() * d.length());
        let s = if along > 0.5 {
            1.0
        } else if along < -0.5 {
            -1.0
        } else {
            return None;
        };
        if sign != 0.0 && s != sign {
            return None;
        }
        sign = s;
    }
    (m.side(rec, uv) == Some(UvSide::Inside)).then_some(sign)
}

/// A range of `n . x` over a face, as computed.
#[derive(Debug, Clone, Copy)]
struct Range {
    lo: f64,
    hi: f64,
    /// The sum of the absolute terms behind the ends, of the points as of `n . x`: their rounding
    /// is relative to this.
    size: f64,
}

impl Range {
    fn finite(self) -> Option<Self> {
        (self.lo.is_finite() && self.hi.is_finite() && self.size.is_finite()).then_some(self)
    }

    /// The range grown past any rounding of its ends.
    fn padded(self) -> Self {
        let slack = 1e-12 * self.size;
        Self {
            lo: self.lo - slack,
            hi: self.hi + slack,
            ..self
        }
    }
}

/// How far rounding alone can carry a value of the size `size` ([`Range::size`]).
fn allowed(size: f64) -> f64 {
    gamma(32) * size
}

/// The sum of the absolute terms of `p . n`.
fn terms(p: Vec3, n: Vec3) -> f64 {
    (p.x * n.x).abs() + (p.y * n.y).abs() + (p.z * n.z).abs()
}

/// The range of `n . x` over the face, its ends known to their rounding: a plane's from its uv
/// box, any other's from the face's cached [`SurfaceBox`] (the box the queries use, kept with the
/// record, so a check pays for it once per face), else as [`face_bound`].
fn face_range<const PAID: bool>(
    rec: &FaceRecord,
    n: Vec3,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Range> {
    m.reads(|| 1)?;
    if !matches!(rec.surface, Surface::Plane(_))
        && let Some(b) = m.surface_box(rec)
    {
        // The cached box of the face over its region: the range of `n . x` over a box is
        // at its corners, one coordinate end per sign of `n`'s component.
        let (lo, hi) = (b.min(), b.max());
        let pick = |c: f64, a: f64, z: f64| {
            if c >= 0.0 {
                (c * a, c * z)
            } else {
                (c * z, c * a)
            }
        };
        let (x, y, z) = (
            pick(n.x, lo.x, hi.x),
            pick(n.y, lo.y, hi.y),
            pick(n.z, lo.z, hi.z),
        );
        let mag = |a: (f64, f64)| a.0.abs().max(a.1.abs());
        let range = Range {
            lo: x.0 + y.0 + z.0,
            hi: x.1 + y.1 + z.1,
            size: mag(x) + mag(y) + mag(z),
        };
        if let Some(range) = range.finite() {
            return Some(range);
        }
    }
    face_bound(rec, n, m)
}

/// [`face_range`] without the cached box: a net's by its control points (the surface lies
/// in their hull while the weights are positive, and the whole net bounds every trim of
/// it), a procedural surface's widened by its bound where that is one, a plane's affine range over the
/// region's uv box, any other kind's by interval arithmetic over that box.
fn face_bound<const PAID: bool>(
    rec: &FaceRecord,
    n: Vec3,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Range> {
    // perf: a net's poles and weights, or a plane's uses, gone through once
    m.reads(|| net(&rec.surface))?;
    m.face(rec)?;
    let hull = |net: &scx_nurbs_surface::NurbsSurface<3>, slack: f64| {
        if net
            .weights()
            .is_some_and(|w| w.points().iter().any(|&x| x <= 0.0))
        {
            return None;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut size = 0.0_f64;
        for p in net.points().points() {
            let d = n.x * p[0] + n.y * p[1] + n.z * p[2];
            lo = lo.min(d);
            hi = hi.max(d);
            size = size.max(terms(Vec3::new(p[0], p[1], p[2]), n));
        }
        let slack = slack * n.length();
        let (lo, hi) = (lo - slack, hi + slack);
        Range { lo, hi, size }.finite()
    };
    match &rec.surface {
        Surface::Nurbs(net) => hull(net, 0.0),
        // a net that states an estimate holds nothing between its samples (row PF7877)
        Surface::Procedural(p) if !p.pad_is_estimate() => hull(p.net(), p.bound()),
        // A plane is affine in uv: its range over a box is at the box's corners.
        Surface::Plane(plane) => {
            // Lines and circles reach their extent to its rounding; a searched extent may fall
            // short of the region by more.
            let closed = |u: &crate::record::EdgeUse| match &u.geom {
                UseGeom::Point(_) => true,
                UseGeom::Pcurve { curve, .. } => {
                    matches!(
                        curve,
                        Curve2::Line(_) | Curve2::Circle(_) | Curve2::Ellipse(_)
                    )
                }
            };
            let e = if rec.loops.iter().flat_map(|l| &l.uses).all(closed) {
                m.extent(rec)?
            } else {
                enclosing(rec, m)?
            };
            let (o, x, y) = plane_axes(plane);
            let (d0, du, dv) = (o.dot(n), x.dot(n), y.dot(n));
            let (ui, vi) = (e.x_interval(), e.y_interval());
            let (a, b) = (du * ui.min(), du * ui.max());
            let (c, d) = (dv * vi.min(), dv * vi.max());
            // The axes are unit vectors rounded, so a coordinate counts whole however square to
            // `n` its axis is.
            let mag = |i: Extent1d| i.min().abs().max(i.max().abs());
            Some(Range {
                lo: d0 + a.min(b) + c.min(d),
                hi: d0 + a.max(b) + c.max(d),
                size: terms(o, n) + mag(ui) + mag(vi),
            })
        }
        surface => {
            let uv = enclosing(rec, m)?;
            m.units(|| 1 + surface.box_work(uv))?;
            let r = surface.range_along(n, uv)?;
            let (lo, hi) = (r.lo, r.hi);
            let size = lo.abs().max(hi.abs());
            Some(Range { lo, hi, size })
        }
    }
}

/// A plane's `S(0, 0)` and its partials, `S = o + u x + v y`.
fn plane_axes(plane: &scx_surface::Plane) -> (Vec3, Vec3, Vec3) {
    let f = plane.frame();
    (f.origin().to_vec(), *f.x(), *f.y())
}

/// A box enclosing the face's region in uv: [`FaceRecord::uv_extent`], which may fall short
/// of a true extreme by `1e-12` of its largest coordinate (at least 1), widened by twice
/// that.
fn enclosing<const PAID: bool>(
    rec: &FaceRecord,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<scx_num::extent2d::Extent2d> {
    let e = m.extent(rec)?;
    let (lo, hi) = (e.min(), e.max());
    let scale = [lo.x, lo.y, hi.x, hi.y]
        .iter()
        .fold(1.0_f64, |m, c| m.max(c.abs()));
    let w = 2e-12 * scale;
    scx_num::extent2d::Extent2d::from_bounds(lo.x - w, lo.y - w, hi.x + w, hi.y + w)
}

/// The planar faces of a shell tried as a support plane before the volume is.
const SUPPORT_TRIES: usize = 3;

fn undecided((shell, m): &(ShellId, Measured)) -> OrientationCause {
    OrientationCause::Undecided {
        shell: *shell,
        volume: m.volume,
        error: m.error,
    }
}

/// A surface whose radius is linear in height: frame, sense, radius at zero and slope.
fn wall(surface: &Surface) -> Option<(&Frame, Sense, f64, f64)> {
    match surface {
        Surface::Cylinder(s) => Some((s.frame(), s.sense(), s.radius().mm(), 0.0)),
        Surface::Cone(s) => Some((s.frame(), s.sense(), s.radius().mm(), s.slope())),
        _ => None,
    }
}

/// A second try at support for a thin shell with a planar cap and straight generators.
/// Project the wall axes *before* enclosing a turn. Projecting a world box instead can
/// put a tilted ring thousands of units either side of its own base. Only a vertex,
/// never the far end of an enclosure, witnesses that the shell actually leaves the cap.
fn cap_support<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    reach: f64,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<bool> {
    m.reads(|| parts.len())?;
    let (cap, side, plane) = parts.iter().find_map(|&(id, side)| {
        let Surface::Plane(p) = &t.faces.get(id)?.surface else {
            return None;
        };
        Some((id, side, p))
    })?;
    let (o, x, y) = plane_axes(plane);
    let n = x.cross(y);
    let project = |v: Vec3| v.map(Ivl::from).dot(n.map(Ivl::from));
    let offset = |p: Vec3| (p.map(Ivl::from) - o.map(Ivl::from)).dot(n.map(Ivl::from));
    let mut heights = Ivl::from(0.0);
    let mut far = 0.0_f64;
    let mut scale = reach.max(o.max_dimension());
    for &(id, _) in parts {
        if id == cap {
            continue;
        }
        let rec = t.faces.get(id)?;
        m.face(rec)?;
        let uv = m.enclosure(rec)?;
        let v = Ivl::new(uv.min().y, uv.max().y);
        let h = if let Surface::Plane(other) = &rec.surface {
            // Include every other cap. Its height is affine in the two trim
            // coordinates, so a cap crossing this plane rules out support.
            let (p, du, dv) = plane_axes(other);
            let u = Ivl::new(uv.min().x, uv.max().x);
            scale = scale.max(p.max_dimension()).max(u.mag()).max(v.mag());
            offset(p) + project(du) * u + project(dv) * v
        } else {
            let (f, sense, r, k) = wall(&rec.surface)?;
            // The radial direction is X cos(theta) + Y sin(theta), for every seam.
            let radial = project(*f.x()).mag() + project(*f.y()).mag();
            let radius = Ivl::from(r) + Ivl::from(k) * v;
            let axis = project(*f.z()) * Ivl::from(sense.sign());
            scale = scale
                .max(f.origin().max_dimension())
                .max(v.mag())
                .max(radius.mag());
            offset(f.origin().to_vec()) + axis * v + Ivl::new(-radial, radial) * radius
        };
        if !h.is_finite() {
            return None;
        }
        heights = heights.hull(h);
        for u in rec.loops.iter().flat_map(|lp| &lp.uses) {
            let p = t.vertices.get(t.edges.get(u.edge)?.ends[0])?.point;
            let d = (p.to_vec() - o).dot(n);
            heights = heights.hull(Ivl::from(d));
            if d.abs() > far.abs() {
                far = d;
            }
        }
    }
    // Allow rounding of the frames and trims.
    let eps = 64.0 * f64::EPSILON * scale;
    beyond(heights, far, eps).map(|front| front == (side == FaceSide::Front))
}

/// Whether a shell that spans `span` of the way along a face's normal, its farthest vertex at
/// `far`, lies wholly in front of the face (behind it: `false`), its places known to `eps`. The
/// vertex stands clear of what `eps` could hide: `eps` holds the rounding of both many times
/// over, so a few of it are enough for a wall 1e-5 thick a kilometre out.
fn beyond(span: Ivl, far: f64, eps: f64) -> Option<bool> {
    if span.lo >= -eps && far > CLEAR * eps {
        Some(true)
    } else if span.hi <= eps && far < -CLEAR * eps {
        Some(false)
    } else {
        None
    }
}

/// How many times the rounding a vertex stands off a support ([`beyond`]).
const CLEAR: f64 = 8.0;

/// [`cap_support`] for a shell of cylinders and cones without a flat face: a ring as wide as the
/// resolution, whose floor is gone. A cylinder with the whole shell outside it (or inside it) is a
/// support too: the space along its axis (or around it) reaches from that face to infinity and
/// meets no other. No axis is taken to be another's: a wall across the cylinder reaches in to its
/// axis ([`spread_about`]).
///
/// Only the narrowest cylinder can have all others outside it and only the widest all inside, so
/// two are tried however many there are.
fn bore_support<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    reach: f64,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<bool> {
    m.reads(|| parts.len())?;
    let mut walls = Vec::with_capacity(parts.len());
    for &(id, side) in parts {
        let rec = t.faces.get(id)?;
        walls.push((rec, side, wall(&rec.surface)?));
    }
    let straight = || walls.iter().filter(|w| w.2.3 == 0.0);
    let narrowest = straight().min_by(|a, b| a.2.2.total_cmp(&b.2.2));
    let widest = straight().max_by(|a, b| a.2.2.total_cmp(&b.2.2));
    let mut tried = narrowest.into_iter().chain(widest);
    tried.find_map(|&(own, side, (frame, sense, r, _))| {
        let (o, z) = (frame.origin(), *frame.z());
        let mut scale = reach.max(o.to_vec().max_dimension()).max(r);
        let mut span = Ivl::from(0.0);
        let mut far = 0.0_f64;
        for &(rec, _, (f, along, r1, k1)) in &walls {
            if core::ptr::eq(rec, own) {
                continue;
            }
            m.face(rec)?;
            let uv = m.enclosure(rec)?;
            let v = Ivl::new(uv.min().y, uv.max().y);
            let radius = Ivl::from(r1) + Ivl::from(k1) * v;
            scale = scale
                .max(f.origin().to_vec().max_dimension())
                .max(v.mag())
                .max(radius.mag());
            let away = spread_about((o, z), (f, along), v, radius) - Ivl::from(r);
            if !away.is_finite() {
                return None;
            }
            span = span.hull(away);
            for u in rec.loops.iter().flat_map(|lp| &lp.uses) {
                let p = t.vertices.get(t.edges.get(u.edge)?.ends[0])?.point;
                let d = z.cross(p - o).length() - r;
                span = span.hull(Ivl::from(d));
                if d.abs() > far.abs() {
                    far = d;
                }
            }
        }
        let eps = 64.0 * f64::EPSILON * scale;
        // The natural normal points off the axis, or to it where the sense is reversed.
        let front = beyond(span, far, eps)? == (sense == Sense::Forward);
        Some(front == (side == FaceSide::Front))
    })
}

/// How far from the line through `o` along `z` a wall about the axis of `f` can stand, over the
/// heights `v` (along the axis, or against it as `along` says) and the radii `radius` it has there.
/// Seen along `z`, a circle square to the wall's axis is an ellipse with the half axes `R` and
/// `R |cos|` of the angle between the two, moved aside with the axis' own point; of those points
/// the farthest is at an end.
fn spread_about((o, z): (Point3, Vec3), (f, along): (&Frame, Sense), v: Ivl, radius: Ivl) -> Ivl {
    let at = |v: f64| {
        z.cross(f.origin() + *f.z() * (along.sign() * v) - o)
            .length()
    };
    let aside = at(v.lo).max(at(v.hi));
    let least = radius.lo.max(-radius.hi).max(0.0);
    let seen = z.dot(*f.z()).abs().min(1.0);
    Ivl::new((least * seen - aside).max(0.0), radius.mag() + aside)
}

/// The volume `parts` (a shell's face sides) enclose, its error and verdict; `None` when the
/// shell is not one this check judges (a face on both sides).
fn measure<const PAID: bool>(
    t: &Tables,
    parts: &[(crate::id::FaceId, FaceSide)],
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Measured> {
    let mut sum = [0.0_f64; 3];
    let mut count = 0.0;
    let mut vertices = Hull3d::EMPTY;
    let mut walls = Hull3d::EMPTY;
    for &(face, _) in parts {
        let rec = t.faces.get(face)?;
        m.face(rec)?;
        if rec.sides[0] == rec.sides[1] {
            return None;
        }
        // A whole rim can have just one vertex. Keep the vertex average as the
        // integration origin but include the trimmed walls in the shell's size.
        if wall(&rec.surface).is_some()
            && let Some(b) = m.surface_box(rec)
        {
            walls.add_extent(b);
        }
        for u in rec.loops.iter().flat_map(|l| &l.uses) {
            let edge = t.edges.get(u.edge)?;
            let p = t.vertices.get(edge.ends[0])?.point;
            sum[0] += p.x;
            sum[1] += p.y;
            sum[2] += p.z;
            count += 1.0;
            vertices.add(p);
        }
    }
    if count == 0.0 {
        return None;
    }
    let c = Vec3::new(sum[0] / count, sum[1] / count, sum[2] / count);
    let vertices = vertices.finish()?;
    let walls = walls.finish();
    let reach = walls.map_or(vertices, |b| vertices.union(b)).max_length();
    let (mut volume, mut error, mut scale) = (0.0, 0.0, 0.0);
    for &(face, side) in parts {
        let rec = t.faces.get(face)?;
        let flux = face_flux(t, rec, c, level, m);
        let Some(flux) = flux else {
            return Some(Measured {
                volume: f64::NAN,
                error: f64::INFINITY,
                verdict: Verdict::Unknown,
                leans: None,
            });
        };
        // The shell on the front side has its region in front: away from it is against the
        // natural normal.
        let sign = match side {
            FaceSide::Front => -1.0,
            FaceSide::Back => 1.0,
        };
        volume += sign * flux.value;
        error += flux.error;
        scale += flux.value.abs();
    }
    let mut verdict = decide(volume, error, scale, FLAT * reach * reach * reach);
    if walls.is_some() && matches!(verdict, Verdict::Flat | Verdict::Unknown) {
        let support = cap_support(t, parts, reach, m).or_else(|| bore_support(t, parts, reach, m));
        verdict = match support {
            Some(true) => Verdict::Positive,
            Some(false) => Verdict::Negative,
            None => {
                // A loose outer box alone cannot excuse an inversion. Without
                // support, only call the shell flat at the span it provably has.
                let span = vertices.max_length();
                decide(volume, error, scale, FLAT * span * span * span)
            }
        };
    }
    let leans = matches!(verdict, Verdict::Flat)
        .then(|| {
            let far = [vertices.min(), vertices.max()]
                .iter()
                .fold(c.max_dimension(), |far, p| {
                    far.max(p.to_vec().max_dimension())
                });
            let mut area = 0.0;
            for &(face, _) in parts {
                area += spread_area(t.faces.get(face)?, m)?;
            }
            let noise = SAFETY * error + FLOOR * scale + allowed(area * (far + reach));
            (volume.abs() > noise).then_some(volume > 0.0)
        })
        .flatten();
    Some(Measured {
        volume,
        error,
        verdict,
        leans,
    })
}

/// The verdict on a volume and its error, `scale` the sum of the faces' absolute terms and
/// `flat` the volume below which a shell encloses nothing.
fn decide(volume: f64, error: f64, scale: f64, flat: f64) -> Verdict {
    let clear = SAFETY * error + FLOOR * scale;
    if !(volume.is_finite() && error.is_finite()) {
        Verdict::Unknown
    } else if volume.abs() <= flat && error <= flat {
        Verdict::Flat
    } else if volume > clear {
        Verdict::Positive
    } else if volume < -clear {
        Verdict::Negative
    } else {
        Verdict::Unknown
    }
}

/// One third of the integral of `(S - c) . (S_u x S_v)` over the face's uv domain, by its
/// loops; `None` where a value is not finite or the surface kind is not one this knows.
fn face_flux<const PAID: bool>(
    t: &Tables,
    face: &FaceRecord,
    c: Vec3,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Estimate> {
    let est = match &face.surface {
        Surface::Plane(_) => plane_flux(t, face, c, level, m)?,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            revolved_flux(face, face.surface.turned()?, c, level, m)?
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => {
            let (lo, hi) = (
                curved_flux(face, c, Rule(level.rules[0]), level, m)?,
                curved_flux(face, c, Rule(level.rules[1]), level, m)?,
            );
            Estimate {
                value: hi,
                error: (hi - lo).abs(),
            }
        }
        _ => return None,
    };
    (est.value.is_finite() && est.error.is_finite()).then_some(Estimate {
        value: est.value / 3.0,
        error: est.error / 3.0,
    })
}

/// A plane's `h` times the area of its loops. `h` is constant over a plane, and the area is
/// `1/2` of the closed integral of `(p - p0) x p'` along the loops, on the edges' own curves
/// (a straight edge exactly, any other by the rules), counter-clockwise about the normal.
///
/// Each loop is closed by the chords between one use's curve end and the next one's start:
/// edges meet at a vertex only within their records, and an open loop's integral depends on
/// `p0`, the plane's origin, by the gaps times its distance (row `PF4060`: a sliver `1e-5`
/// thick, 5 mm long, read `+2.2e-6` for a true `-1.8e-10` from an origin 5 mm off). Closed,
/// the area is the loop's own, whatever `p0` is.
fn plane_flux<const PAID: bool>(
    t: &Tables,
    face: &FaceRecord,
    c: Vec3,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Estimate> {
    m.face(face)?;
    m.points(false, 1)?;
    let jet = face
        .surface
        .jet::<1>(Point2::new(0.0, 0.0), [Approach::Above; 2]);
    let n = jet.get(1, 0)?.cross(jet.get(0, 1)?);
    let p0 = jet.point();
    let h = (p0 - c).dot(n);
    let at = Point3::new(p0.x, p0.y, p0.z);
    let (mut area, mut error) = (0.0, 0.0);
    let chord = |a: Point3, b: Point3| 0.5 * (a - at).cross(b - at).dot(n);
    for l in &face.loops {
        // The loop's first curve start and the last curve end so far.
        let mut ends: Option<(Point3, Point3)> = None;
        for u in &l.uses {
            let sign = match u.sense {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let edge = t.edges.get(u.edge)?;
            let EdgeShape::Curve { curve, interval } = &edge.shape else {
                continue;
            };
            // its ends for the chords, and again for a line's or an arc's share
            m.points(matches!(curve, Curve::Nurbs(_)), 4)?;
            let (lo, hi) = (interval.min(), interval.max());
            let (from, to) = match u.sense {
                Sense::Forward => (curve.point(lo), curve.point(hi)),
                Sense::Reversed => (curve.point(hi), curve.point(lo)),
            };
            ends = Some(match ends {
                None => (from, to),
                Some((first, last)) => {
                    area += chord(last, from);
                    (first, to)
                }
            });
            area += sign * use_area(curve, (lo, hi), at, n, level, &mut error, m)?;
        }
        if let Some((first, last)) = ends {
            area += chord(last, first);
        }
    }
    Some(Estimate {
        value: h * area,
        error: h.abs() * error,
    })
}

/// `1/2` the integral of `(p - at) x p'` . `n` along `curve` over `[lo, hi]` (forward), a
/// line and a conic exactly, any other curve by the level's rules, whose difference is
/// added to `error`.
fn use_area<const PAID: bool>(
    curve: &Curve,
    (lo, hi): (f64, f64),
    at: Point3,
    n: Vec3,
    level: Level,
    error: &mut f64,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<f64> {
    if let Curve::Line(_) = curve {
        let (a, b) = (curve.point(lo) - at, curve.point(hi) - at);
        return Some(0.5 * a.cross(b).dot(n));
    }
    if let Curve::Circle(_) | Curve::Ellipse(_) = curve {
        // `p = C + A cos t + B sin t` in its angle `t`: `p'' = C - p` and `p' x p''` is
        // the constant `A x B`, so the integral of `(p - at) x p'` is
        // `(C - at) x (p(hi) - p(lo)) + (A x B) (hi - lo)`.
        let j = curve.jet::<2>(lo, Approach::Above);
        let centre = j.point + j.d[1];
        let axb = j.d[0].cross(j.d[1]);
        let chord = curve.point(hi) - j.point;
        return Some(0.5 * ((centre - at).cross(chord) + axb * (hi - lo)).dot(n));
    }
    let mut sweep = |rule: Rule| {
        edge_panels(curve, lo, hi, level, m)?
            .into_iter()
            .try_fold(0.0, |acc, (a, b)| {
                m.points(matches!(curve, Curve::Nurbs(_)), rule.nodes())?;
                gauss(rule, a, b, |s| {
                    let j = curve.jet::<1>(s, Approach::Above);
                    Some(0.5 * (j.point - at).cross(j.d[0]).dot(n))
                })
                .map(|x| acc + x)
            })
    };
    let (coarse, fine) = (sweep(Rule(level.rules[0]))?, sweep(Rule(level.rules[1]))?);
    *error += (fine - coarse).abs();
    Some(fine)
}

/// The pieces of an edge's curve over `[lo, hi]`: a polyline's corners cut, the rest in eighths.
fn edge_panels<const PAID: bool>(
    curve: &Curve,
    lo: f64,
    hi: f64,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Vec<(f64, f64)>> {
    let mut cuts: Vec<f64> = Vec::new();
    if let Curve::Nurbs(n) = curve
        && n.degree() < 2
    {
        m.reads(|| n.knots().len())?;
        cuts.extend(n.knots().iter().copied().filter(|&k| k > lo && k < hi));
        cuts.dedup();
    }
    m.reads(|| (1 + cuts.len()) * level.curve_parts)?;
    let mut out = Vec::new();
    let mut ends = vec![lo];
    ends.extend(cuts);
    ends.push(hi);
    for w in ends.windows(2) {
        if let [x, y] = *w {
            out.extend(cut(x, y, &[], level.curve_parts));
        }
    }
    Some(out)
}

/// The integral of `g` over `[a, b]` by `rule`; `None` when `g` has none.
fn gauss(rule: Rule, a: f64, b: f64, mut g: impl FnMut(f64) -> Option<f64>) -> Option<f64> {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = 0.0;
    for &(x, w) in rule.0 {
        sum += w * (g(mid - half * x)? + g(mid + half * x)?);
    }
    Some(sum * half)
}

/// A surface's break lines, found once per face: an analytic kind's arc joins (each arc is
/// its own formula) and a net's corners, its knots of full multiplicity (between corners a
/// spline is smooth, so its spans are grouped, see [`Net::parts`]).
struct Net<'a> {
    surface: &'a Surface,
    /// The corners of the net, along `u` and `v`, in order.
    corners: [Vec<f64>; 2],
    /// Its distinct knots, in order.
    knots: [Vec<f64>; 2],
}

/// The most corners of a net kept as breaks along one direction of one integral.
const MAX_CORNERS: usize = 12;

impl<'a> Net<'a> {
    fn new<const PAID: bool>(surface: &'a Surface, m: &mut Meter<'_, '_, PAID>) -> Option<Self> {
        let mut corners: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        let mut knots: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        if let Some(net) = surface.net() {
            m.reads(|| net.knots(ParamAxis::U).len() + net.knots(ParamAxis::V).len())?;
            for (dir, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
                let all = net.knots(axis);
                let degree = net.degree(axis);
                let (Some(c), Some(k)) = (corners.get_mut(dir), knots.get_mut(dir)) else {
                    continue;
                };
                // The knots are sorted: a run of equal ones is one distinct knot.
                for run in all.chunk_by(|a, b| a == b) {
                    if let Some(&x) = run.first() {
                        k.push(x);
                        if run.len() >= degree {
                            c.push(x);
                        }
                    }
                }
            }
        }
        Some(Self {
            surface,
            corners,
            knots,
        })
    }

    /// The break lines across direction `dir` (0 for `u`) strictly inside `(lo, hi)`, in
    /// order. A net with a corner at every span (a polyline, a chain of arcs) would cost a
    /// piece each: a spread of them is kept, and the two rules say if that was enough.
    fn breaks(&self, dir: usize, lo: f64, hi: f64) -> Vec<f64> {
        let domain = self.surface.domain();
        let arcs = match (self.surface, dir) {
            (
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
                0,
            ) => domain.u.period().map(Arcs::turn),
            (Surface::Sphere(_), _) => Some(Arcs::half()),
            (Surface::Torus(_), _) => domain.v.period().map(Arcs::turn),
            (Surface::Nurbs(_) | Surface::Procedural(_), _) => {
                let corners = self.corners.get(dir).map_or(&[][..], Vec::as_slice);
                return spread(corners, lo, hi, MAX_CORNERS);
            }
            _ => None,
        };
        arcs.and_then(|a| a.breaks(lo, hi)).unwrap_or_default()
    }

    /// Whether the net may have knots that are not among its [`breaks`](Self::breaks).
    fn has_more_knots(&self) -> bool {
        self.knots
            .iter()
            .zip(&self.corners)
            .any(|(k, c)| k.len() > c.len() || c.len() > MAX_CORNERS)
    }

    /// At most `most` of the net's knots across `dir` strictly inside `(lo, hi)`, in order.
    fn inner_knots(&self, dir: usize, lo: f64, hi: f64, most: usize) -> Vec<f64> {
        spread(self.knots.get(dir).map_or(&[], Vec::as_slice), lo, hi, most)
    }

    /// The pieces a stretch `[lo, hi]` across `dir` is cut into, one of `stretches`: one for
    /// an analytic arc, and for a net one per knot span up to `groups`, so a net of
    /// thousands of spans costs what a small one does.
    fn parts(&self, dir: usize, lo: f64, hi: f64, stretches: usize, groups: usize) -> usize {
        let Some(all) = self.knots.get(dir).filter(|k| !k.is_empty()) else {
            return 1;
        };
        let from = all.partition_point(|&k| k <= lo);
        let to = all.partition_point(|&k| k < hi);
        let spans = 1 + to.saturating_sub(from);
        spans.div_ceil(stretches.max(1)).clamp(1, groups)
    }
}

/// Those of `all` (sorted) strictly inside `(lo, hi)`: a spread of them where they are more than
/// `most`, none for 0.
fn spread(all: &[f64], lo: f64, hi: f64, most: usize) -> Vec<f64> {
    if most == 0 {
        return Vec::new();
    }
    let from = all.partition_point(|&k| k <= lo);
    let to = all.partition_point(|&k| k < hi);
    let inside = all.get(from..to).unwrap_or(&[]);
    let step = inside.len().div_ceil(most).max(1);
    inside.iter().copied().step_by(step).collect()
}

/// `pieces` (in order, end to end) each cut at those of `at` (sorted) strictly inside it.
fn cut_again(pieces: Vec<(f64, f64)>, at: &[f64]) -> Vec<(f64, f64)> {
    if at.is_empty() {
        return pieces;
    }
    let mut out = Vec::with_capacity(pieces.len() + at.len());
    let mut at = at.iter().copied().peekable();
    for (lo, hi) in pieces {
        let mut from = lo;
        while let Some(k) = at.next_if(|&k| k < hi) {
            if k > from {
                out.push((from, k));
                from = k;
            }
        }
        out.push((from, hi));
    }
    out
}

/// `[lo, hi]` cut at `cuts` (sorted, strictly inside), each stretch in `parts`.
fn cut(lo: f64, hi: f64, cuts: &[f64], parts: usize) -> Vec<(f64, f64)> {
    let mut ends = Vec::with_capacity(cuts.len() + 2);
    ends.push(lo);
    ends.extend_from_slice(cuts);
    ends.push(hi);
    let mut out = Vec::new();
    for w in ends.windows(2) {
        let [x, y] = *w else { continue };
        for i in 0..parts {
            let at = |k: usize| x + (y - x) * k as f64 / parts as f64;
            out.push((at(i), at(i + 1)));
        }
    }
    out
}

/// The pieces of a pcurve over `[lo, hi]`: its own knots end one; a line in uv is cut
/// where it crosses a break of the surface in `v`; any other curve is cut at the knots of
/// the 3-D curve it charts ([`knots_on`]) and in the level's pieces spread over the stretches
/// between.
fn panels<const PAID: bool>(
    curve: &Curve2,
    lo: f64,
    hi: f64,
    net: Option<&Net<'_>>,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Vec<(f64, f64)>> {
    let mut cuts: Vec<f64> = Vec::new();
    // A curve of degree 2 or more is smooth enough between its knots (and its sampled
    // pieces are checked by their two rules); a polyline's corners are cut.
    if let Curve2::Nurbs(n) = curve
        && n.degree() < 2
    {
        m.reads(|| n.knots().len())?;
        cuts.extend(n.knots().iter().copied().filter(|&k| k > lo && k < hi));
        cuts.dedup();
    }
    let mut out = Vec::new();
    let mut ends = vec![lo];
    ends.extend(cuts);
    ends.push(hi);
    for w in ends.windows(2) {
        let [x, y] = *w else { continue };
        match (curve, net) {
            (Curve2::Line(_), Some(s)) => {
                let (p, q) = (m.point(curve, x)?, m.point(curve, y)?);
                let dv = q.y - p.y;
                let (low, high) = (p.y.min(q.y), p.y.max(q.y));
                let on_line = |heights: Vec<f64>| {
                    let mut at: Vec<f64> = heights
                        .into_iter()
                        .map(|k| x + (y - x) * (k - p.y) / dv)
                        .collect();
                    at.sort_by(f64::total_cmp);
                    at
                };
                let at = on_line(s.breaks(1, low, high));
                let knots = on_line(s.inner_knots(1, low, high, level.knots));
                let parts = level.split * s.parts(1, low, high, at.len() + 1, level.groups);
                m.reads(|| (1 + at.len()) * parts + knots.len())?;
                out.extend(cut_again(cut(x, y, &at, parts), &knots));
            }
            (Curve2::Line(_), None) => out.push((x, y)),
            _ => {
                m.reads(|| poles(curve))?;
                let at = knots_on(curve, x, y);
                // The level's pieces spread over the stretches between knots, one at least
                // in each.
                let parts = level.curve_parts.div_ceil(at.len() + 1);
                m.reads(|| (1 + at.len()) * parts)?;
                out.extend(cut(x, y, &at, parts));
            }
        }
    }
    Some(out)
}

/// The distinct knots strictly inside `(lo, hi)` of a pcurve that is a NURBS 3-D curve
/// through an analytic surface's chart ([`Curve2::OnChart`]), on the pcurve's parameter, in
/// order; none for any other pcurve. Between two knots the curve is one rational piece, so
/// the rules see a smooth integrand; across one they need not (a screw's helix edge has a
/// knot every eighth of a turn or less), and a fixed number of pieces over hundreds of turns
/// leaves each piece across many of them: the rules then never agree (PF1750).
fn knots_on(curve: &Curve2, lo: f64, hi: f64) -> Vec<f64> {
    let Some((knots, _)) = (match curve {
        Curve2::OnChart(on) => on.knots(),
        _ => None,
    }) else {
        return Vec::new();
    };
    let mut at: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .collect();
    at.dedup();
    at
}

/// Rounding of a straight generator's two primitives in [`Turned::meridian`].
/// The first is multiplied by a dot product with a difference of radial
/// vectors. Only the transverse offset multiplies the endpoint errors.
/// The dot product itself can round at the full offset, but multiplies the
/// *difference* of the primitives, at most max |radius| times the span.
/// The second primitive includes the axial offset only through the slope.
fn meridian_rounding(surface: &Surface, c: Point3, angle: f64, a: f64, b: f64) -> f64 {
    let Some((frame, _, r, k)) = wall(surface) else {
        return 0.0;
    };
    let local = frame.to_local(c);
    let transverse = local.x.abs() + local.y.abs();
    let distance = (frame.origin() - c).length();
    let v = a.abs().max(b.abs());
    let radius = r + k.abs() * v;
    let span = (b - a).abs() + f64::EPSILON * v;
    let endpoints = v * (2.0 * transverse + angle * (r + k.abs() * distance));
    32.0 * f64::EPSILON * radius * (endpoints + 2.0 * distance * span)
}

/// The integral of `h` over a cylinder, cone, sphere or torus face's uv domain, in closed
/// form ([`Turned`]): the closed integral over its loops of `P dphi`, exact on a
/// meridian line and zero on a parallel; any other pcurve by the level's two rules (its
/// error their difference).
fn revolved_flux<const PAID: bool>(
    face: &FaceRecord,
    rev: Turned,
    c: Vec3,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<Estimate> {
    m.reads(|| 1 + 2 * face.loops.len())?;
    m.face(face)?;
    let c = Point3::new(c.x, c.y, c.z);
    let net = Net::new(&face.surface, m)?;
    let (mut value, mut error) = (0.0, 0.0);
    // A sewn spherical face can retain the two poles as point
    // loops but lose the meridian joining them. The remaining
    // loops trim the whole chart. Its horizontal sides give zero
    // here (dphi = 0), but the two copies of the missing meridian
    // differ by one turn in theta. Include their net flux once.
    if matches!(face.surface, Surface::Sphere(_)) {
        let isolated = |v| {
            face.loops.iter().any(|lp| {
                matches!(lp.uses.as_slice(), [u] if matches!(&u.geom, UseGeom::Point(p) if p.y == v))
            })
        };
        if isolated(0.) && isolated(1.) {
            value += rev.meridian(
                c,
                rev.theta(0.),
                rev.theta(1.),
                rev.phi(0.).0,
                rev.phi(1.).0,
            );
        }
    }
    for lp in &face.loops {
        // Any one `theta` serves as the reference of a loop: the constant drops from a
        // closed integral of `dphi`.
        let theta0 = rev.theta(match &lp.uses.first()?.geom {
            UseGeom::Pcurve { curve, interval } => m.point(curve, interval.min())?.x,
            UseGeom::Point(p) => p.x,
        });
        for u in &lp.uses {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let sign = match u.sense {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let (lo, hi) = (interval.min(), interval.max());
            if let Curve2::Line(_) = curve {
                let (p, q) = (m.point(curve, lo)?, m.point(curve, hi)?);
                if p.y == q.y {
                    continue;
                }
                if p.x == q.x {
                    let theta = rev.theta(p.x);
                    let (pa, pb) = (rev.phi(p.y).0, rev.phi(q.y).0);
                    value += sign * rev.meridian(c, theta0, theta, pa, pb);
                    error +=
                        meridian_rounding(&face.surface, c, theta0.abs() + theta.abs(), pa, pb);
                    continue;
                }
            }
            let mut sweep = |rule: Rule| {
                panels(curve, lo, hi, Some(&net), level, m)?
                    .into_iter()
                    .try_fold(0.0, |acc, (a, z)| {
                        m.points(stores(curve), rule.nodes())?;
                        gauss(rule, a, z, |t| {
                            let jet = curve.jet::<1>(t, Approach::Above);
                            let (p, dv) = (jet.point, jet.d[0].y);
                            if dv == 0.0 {
                                return Some(0.0);
                            }
                            let (phi, dphi) = rev.phi(p.y);
                            Some(rev.potential(c, theta0, rev.theta(p.x), phi) * dphi * dv)
                        })
                        .map(|x| acc + x)
                    })
            };
            let (coarse, fine) = (sweep(Rule(level.rules[0]))?, sweep(Rule(level.rules[1]))?);
            value += sign * fine;
            error += (fine - coarse).abs();
        }
    }
    Some(Estimate { value, error })
}

/// Whether the points of `curve` are found from stored poles.
const fn stores(curve: &Curve2) -> bool {
    matches!(curve, Curve2::Nurbs(_) | Curve2::OnChart(_))
}

/// How many points of a bicubic net, each with its partials, one unit pays for where a row of them is
/// read at one `v`.
const JETS_A_UNIT: usize = 8;

/// The poles a point of a bicubic net is summed from.
const BICUBIC: usize = 4 * 4;

/// The [`Meter::reads`] of a point of `surface` in such a row: a unit for each [`JETS_A_UNIT`] of them up
/// to a bicubic net's degrees. Where a degree is higher, in proportion to the poles the point is summed
/// from or, where that is more, to the square of the order along `u`, whose basis is read at each point.
/// A unit for each point that is solved for from the surface's definition.
fn jet_reads(surface: &Surface) -> usize {
    let least = READ_PER_UNIT / JETS_A_UNIT;
    match surface {
        Surface::Procedural(p) if p.exact_net().is_none() => READ_PER_UNIT,
        _ => surface.net().map_or(least, |net| {
            let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| net.degree(axis) + 1);
            (least * u * u.max(v)).div_ceil(BICUBIC).max(least)
        }),
    }
}

/// The integral of `h` over the face's uv domain, by Green's theorem and `rule`.
fn curved_flux<const PAID: bool>(
    face: &FaceRecord,
    c: Vec3,
    rule: Rule,
    level: Level,
    m: &mut Meter<'_, '_, PAID>,
) -> Option<f64> {
    m.face(face)?;
    let surface = &face.surface;
    let net = Net::new(surface, m)?;
    let reads = jet_reads(surface);
    // Every inner integral runs along `u` at one `v`: the basis or the profile at that `v` is
    // read once for all its nodes.
    let mut jets = surface.jets::<1>();
    let mut total = 0.0;
    for lp in &face.loops {
        // Any one `u` serves as the reference of a loop: the constant drops from a closed
        // integral of `dv`.
        let uref = match &lp.uses.first()?.geom {
            UseGeom::Pcurve { curve, interval } => m.point(curve, interval.min())?.x,
            UseGeom::Point(p) => p.x,
        };
        for u in &lp.uses {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let sign = match u.sense {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let mut piece = 0.0;
            for (a, z) in panels(curve, interval.min(), interval.max(), Some(&net), level, m)? {
                m.points(stores(curve), rule.nodes())?;
                piece += gauss(rule, a, z, |t| {
                    let jet = curve.jet::<1>(t, Approach::Above);
                    let (p, dv) = (jet.point, jet.d[0].y);
                    if dv == 0.0 {
                        return Some(0.0);
                    }
                    let (lo, hi) = (uref.min(p.x), uref.max(p.x));
                    let cuts = net.breaks(0, lo, hi);
                    let mut inner = 0.0;
                    let parts = level.split * net.parts(0, lo, hi, cuts.len() + 1, level.groups);
                    let knots = net.inner_knots(0, lo, hi, level.knots);
                    m.reads(|| {
                        let pieces = (1 + cuts.len()) * parts + knots.len();
                        pieces * (1 + reads * rule.nodes())
                    })?;
                    for (s0, s1) in cut_again(cut(lo, hi, &cuts, parts), &knots) {
                        inner += gauss(rule, s0, s1, |s| {
                            let j = jets.jet(Point2::new(s, p.y), [Approach::Above; 2]);
                            let n = j.get(1, 0)?.cross(j.get(0, 1)?);
                            Some((j.point() - c).dot(n))
                        })?;
                    }
                    // The integral from `uref` to `u`, signed by which is larger.
                    let inner = if p.x >= uref { inner } else { -inner };
                    Some(inner * dv)
                })?;
            }
            total += sign * piece;
        }
    }
    Some(total)
}

/// A single spline rim may be split into many edge uses with no change in
/// the parametrisation. Enclose its signed area directly from the control
/// polygons, without materialising a tree for the trims. Real discontinuities,
/// mixed traces, rational curves and unresolved signs take the ordinary path.
fn closed_box<const PAID: bool>(
    rec: &FaceRecord,
    pay: &mut Meter<'_, '_, PAID>,
) -> Option<scx_num::extent2d::Extent2d> {
    use scx_num::{extent2d::Extent2d, interval::Ivl};
    let [rim] = rec.loops.as_slice() else {
        return None;
    };
    let first = rim.uses.first()?;
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(c),
        ..
    } = &first.geom
    else {
        return None;
    };
    let d = c.domain();
    let pts = c.points();
    let kv = c.knots();
    let m = c.degree();
    pay.reads(|| rim.uses.len())?;
    // perf: its knots and poles gone through, each span's poles for the area, and a use whose curve is
    // another copy compared with the first
    pay.reads(|| {
        let copies = rim.uses.iter().filter(|u| {
            matches!(&u.geom, UseGeom::Pcurve { curve: Curve2::Nurbs(q), .. }
                if !std::sync::Arc::ptr_eq(c, q))
        });
        (1 + copies.count()) * (pts.len() + kv.len()) + pts.len() * (m + 1)
    })?;
    if c.knot_vector().check_continuous().is_err()
        || c.is_rational()
        || m == 0
        || pts.first()? != pts.last()?
        || kv.first() != kv.get(m)
        || kv.last() != kv.get(pts.len())
    {
        return None;
    }
    let mut prev = None;
    let mut turns = 0;
    for u in &rim.uses {
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(q),
            interval,
        } = &u.geom
        else {
            return None;
        };
        if u.sense != first.sense
            || interval.min() < d.min()
            || interval.max() > d.max()
            || interval.min() >= interval.max()
            || (!std::sync::Arc::ptr_eq(c, q) && q != c)
        {
            return None;
        }
        let (a, b) = if first.sense == Sense::Forward {
            (interval.min(), interval.max())
        } else {
            (interval.max(), interval.min())
        };
        if let Some(t) = prev
            && t != a
        {
            return None;
        }
        prev = Some(if b == d.max() {
            turns += 1;
            d.min()
        } else if b == d.min() {
            turns += 1;
            d.max()
        } else {
            b
        });
    }
    let UseGeom::Pcurve { interval, .. } = &first.geom else {
        return None;
    };
    if turns != 1
        || prev?
            != if first.sense == Sense::Forward {
                interval.min()
            } else {
                interval.max()
            }
    {
        return None;
    }
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for p in pts {
        for ((a, b), &x) in min.iter_mut().zip(&mut max).zip(p) {
            *a = a.min(x);
            *b = b.max(x);
        }
    }
    let bx = Extent2d::from_bounds(min[0], min[1], max[0], max[1])?;
    let mid = Ivl::from(bx.mid().x);
    let mut area = Ivl::from(0.);
    for i in m..pts.len() {
        let (a, b) = (*kv.get(i)?, *kv.get(i + 1)?);
        if a == b {
            continue;
        }
        // On this span only controls i-m..=i contribute to X. The p-1
        // derivative spline of Y uses the corresponding m adjacent differences.
        let mut x = Ivl::from(pts.get(i)?[0]);
        let mut dy: Option<Ivl> = None;
        for j in i - m..i {
            x = x.hull(Ivl::from(pts.get(j)?[0]));
            let span = Ivl::from(*kv.get(j + m + 1)?) - Ivl::from(*kv.get(j + 1)?);
            if span.lo <= 0. {
                return None;
            }
            let step = (Ivl::from(pts.get(j + 1)?[1]) - Ivl::from(pts.get(j)?[1])) / span;
            dy = Some(dy.map_or(step, |v| v.hull(step)));
        }
        area = area + (x - mid) * dy? * (Ivl::from(b) - Ivl::from(a));
    }
    // The omitted positive common factor is the spline degree.
    let sign = area * Ivl::from(first.sense.sign());
    (sign.is_finite() && sign.lo > 0.).then_some(bx)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::budget::{Budget, Stop};

    /// What `read` gives where it is paid for: the same as where nobody pays and with exactly the units
    /// it takes, and a refusal told apart with one less.
    fn paid<T: core::fmt::Debug>(
        free: impl Fn(&mut Meter<'_, '_, false>) -> T,
        read: impl Fn(&mut Meter<'_, '_, true>) -> T,
    ) -> T {
        let stop = Stop::new();
        let within = |limit: u64| {
            let mut budget = Budget::new(limit);
            let (got, settled) = {
                let mut purse = Purse::new(&mut budget, &stop);
                let mut m = Meter::new(&mut purse);
                let got = read(&mut m);
                (got, m.settled())
            };
            (got, settled, budget.used())
        };
        let free = free(&mut Meter::new(&mut Purse::free()));
        let (got, settled, used) = within(u64::MAX);
        assert_eq!(settled, Ok(()));
        // as text: an open volume is no number, equal to nothing
        assert_eq!(format!("{got:?}"), format!("{free:?}"));
        let (got, settled, _) = within(used);
        assert_eq!(settled, Ok(()));
        assert_eq!(format!("{got:?}"), format!("{free:?}"));
        if used > 0 {
            for limit in [used - 1, used / 2] {
                assert!(matches!(within(limit).1, Err(FinishCause::Exhausted(_))));
            }
        }
        free
    }

    /// [`paid`] of a reading by a meter of either kind.
    macro_rules! paid {
        (|$m:ident| $read:expr) => {
            paid(|$m| $read, |$m| $read)
        };
    }

    type Parts<'a> = &'a [(crate::id::FaceId, FaceSide)];

    fn measure(t: &Tables, parts: Parts<'_>, level: Level) -> Option<Measured> {
        paid!(|m| super::measure(t, parts, level, m))
    }

    fn cap_support(t: &Tables, parts: Parts<'_>, reach: f64) -> Option<bool> {
        paid!(|m| super::cap_support(t, parts, reach, m))
    }

    fn bore_support(t: &Tables, parts: Parts<'_>, reach: f64) -> Option<bool> {
        paid!(|m| super::bore_support(t, parts, reach, m))
    }

    fn face_bound(rec: &FaceRecord, n: Vec3) -> Option<Range> {
        paid!(|m| super::face_bound(rec, n, m))
    }

    fn face_range(rec: &FaceRecord, n: Vec3) -> Option<Range> {
        paid!(|m| super::face_range(rec, n, m))
    }

    fn curved_flux(face: &FaceRecord, c: Vec3, rule: Rule, level: Level) -> Option<f64> {
        paid!(|m| super::curved_flux(face, c, rule, level, m))
    }

    fn panels(
        curve: &Curve2,
        lo: f64,
        hi: f64,
        net: Option<&Net<'_>>,
        level: Level,
    ) -> Vec<(f64, f64)> {
        paid!(|m| super::panels(curve, lo, hi, net, level, m)).unwrap()
    }

    fn net_of(surface: &Surface) -> Net<'_> {
        Net::new(surface, &mut Meter::<false>::new(&mut Purse::free())).unwrap()
    }

    /// The three faces left by the cut in #2463, built directly so the checker
    /// can be tested independently of booleans. Split the common rim only where
    /// the two seams actually meet it.
    fn cone_ring(apex: bool, a: f64, b: f64) -> (crate::Brep, ShellId) {
        use crate::{Document, Draft, EdgeGeom, EdgeUse, LoopRecord, ShellRecord, VertexRecord};
        use Sense::{Forward, Reversed};
        use core::f64::consts::TAU;
        use scx_curve::{AngleAxis, AngleLine2, Circle, Line, Line2};
        use scx_num::extent1d::Extent1d;
        use scx_num::fmath;
        use scx_num::units::Length;
        use scx_num::vector2d::Vec2;
        use scx_surface::{Cone, Cylinder, Plane, pcurve_of};

        let doc = Document::default();
        let mut d = Draft::new();
        let solid = d.add_region(true).unwrap();
        let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let (r, gap, height) = (30_000.0, 2e-5, 40_000.0);
        let (bore, h) = (r - gap, gap / 0.75);
        let mm = Length::from_mm;
        let frame = |angle, z, up| {
            let (s, c) = fmath::sin_cos(angle);
            Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z * up, Vec3::new(c, s, 0.0)).unwrap()
        };
        let circle = |angle, z, radius| {
            Curve::Circle(Circle::new(frame(angle, z, 1.0), mm(radius), Forward).unwrap())
        };
        let edge = |d: &mut Draft, curve, interval, ends| {
            d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap()
        };
        let span = |end| Extent1d::new(0.0, end).unwrap();
        let top = |s| circle(s, h, bore).point(0.0);
        let va = d.add_vertex(VertexRecord::new(top(a))).unwrap();
        let (cone_rim, bore_rim) = if a == b {
            let e = edge(&mut d, circle(a, h, bore), span(TAU), [va, va]);
            let one = (va, vec![(e, span(TAU), 0.0)]);
            (one.clone(), one)
        } else {
            let vb = d.add_vertex(VertexRecord::new(top(b))).unwrap();
            let turn = if a < b { b - a } else { TAU + b - a };
            let first = edge(&mut d, circle(a, h, bore), span(turn), [va, vb]);
            let last = edge(&mut d, circle(b, h, bore), span(TAU - turn), [vb, va]);
            (
                (
                    va,
                    vec![(first, span(turn), 0.0), (last, span(TAU - turn), turn)],
                ),
                (
                    vb,
                    vec![
                        (last, span(TAU - turn), 0.0),
                        (first, span(turn), TAU - turn),
                    ],
                ),
            )
        };

        let cap = Surface::Plane(Plane::new(Frame::WORLD));
        let mut loops = Vec::new();
        for (is_cone, angle, radius, (tip, rim)) in
            [(true, a, r, cone_rim), (false, b, bore, bore_rim)]
        {
            let base = circle(angle, 0.0, radius);
            let start = base.point(0.0);
            let v = d.add_vertex(VertexRecord::new(start)).unwrap();
            let bottom = edge(&mut d, base.clone(), span(TAU), [v, v]);
            let on_cap = UseGeom::Pcurve {
                curve: pcurve_of(&base, &cap, span(TAU), doc.resolution()).unwrap(),
                interval: span(TAU),
            };
            let sense = if is_cone { Forward } else { Reversed };
            loops.push(LoopRecord::new(vec![EdgeUse::new(bottom, sense, on_cap)]));

            let (wall, arcs, direction, z0) = if is_cone {
                let (z, up, r0, dir) = if apex {
                    (height, -1.0, 0.0, Reversed)
                } else {
                    (0.0, 1.0, r, Forward)
                };
                let c =
                    Cone::new(frame(a, z, up), mm(r0), fmath::atan(-up * 0.75), Forward).unwrap();
                (Surface::Cone(c), Cone::arcs(), dir, z)
            } else {
                let c = Cylinder::new(frame(b, -0.25 * height, 1.0), mm(bore), Forward).unwrap();
                (Surface::Cylinder(c), c.arcs(), Forward, 0.25 * height)
            };
            let row = |offset, z, interval| UseGeom::Pcurve {
                curve: Curve2::AngleLine(
                    AngleLine2::new(
                        arcs,
                        AngleAxis::U,
                        direction.sign() * offset,
                        direction,
                        z,
                        0.0,
                    )
                    .unwrap(),
                ),
                interval,
            };
            let line = Curve::Line(Line::new(start, top(angle) - start).unwrap());
            let seam = edge(&mut d, line, span(1.0), [v, tip]);
            let at = |turn| UseGeom::Pcurve {
                curve: Curve2::Line(
                    Line2::new(
                        Point2::new(arcs.parameter(direction.sign() * turn), z0),
                        Vec2::new(0.0, direction.sign() * h),
                    )
                    .unwrap(),
                ),
                interval: span(1.0),
            };
            let mut uses = vec![
                EdgeUse::new(bottom, Forward, row(0.0, z0, span(TAU))),
                EdgeUse::new(seam, Forward, at(TAU)),
            ];
            for &(e, interval, offset) in rim.iter().rev() {
                uses.push(EdgeUse::new(
                    e,
                    Reversed,
                    row(offset, z0 + direction.sign() * h, interval),
                ));
            }
            uses.push(EdgeUse::new(seam, Reversed, at(0.0)));
            let sides = if is_cone {
                [outer, inner]
            } else {
                [inner, outer]
            };
            d.add_face(FaceRecord::new(wall, sides, vec![LoopRecord::new(uses)]))
                .unwrap();
        }
        d.add_face(FaceRecord::new(cap, [inner, outer], loops))
            .unwrap();
        (d.finish(&doc).unwrap().0, inner)
    }

    /// The threads that had a point of a pcurve by [`Meter::point`], once for each.
    static EVALUATED: std::sync::Mutex<Vec<std::thread::ThreadId>> = std::sync::Mutex::new(vec![]);

    /// Notes one point.
    pub(super) fn evaluate() {
        EVALUATED.lock().unwrap().push(std::thread::current().id());
    }

    /// How many points this thread has had.
    fn evaluated() -> usize {
        let me = std::thread::current().id();
        EVALUATED
            .lock()
            .unwrap()
            .iter()
            .filter(|t| **t == me)
            .count()
    }

    /// The point a loop's integral starts from and the ends of a line are paid for before they are found:
    /// with what is paid for the loops and knots alone, no more points are had than the rest of its last
    /// unit holds, and none of a curve with stored poles.
    #[test]
    fn a_loops_first_points_are_paid_for_before_they_are_found() {
        use crate::id::EdgeId;
        use crate::record::{EdgeUse, LoopRecord};
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::NurbsSurface;
        use std::sync::Arc;

        let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let corners = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
        ];
        let net = scx_nurbs_surface::Net::new(2, 2, corners).unwrap();
        let net = NurbsSurface::new(flat(), flat(), net, None).unwrap();
        let ball = scx_surface::Sphere::new(
            Frame::WORLD,
            scx_num::units::Length::from_mm(1.0),
            Sense::Forward,
        );
        let spline = NurbsCurve::new(flat(), vec![[0.5, 0.25], [0.5, 0.75]], None).unwrap();
        let line = scx_curve::Line2::new(
            Point2::new(0.5, 0.25),
            scx_num::vector2d::Vec2::new(0.0, 0.5),
        );
        let level = LEVELS[0];
        let n = 2053_usize;
        // The points had and the units used where `limit` is all there is.
        let run = |surface: &Surface, curve: &Curve2, limit: u64| {
            let one = || {
                let geom = UseGeom::Pcurve {
                    curve: curve.clone(),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                LoopRecord::new(vec![EdgeUse::new(
                    EdgeId::from_raw(0),
                    Sense::Forward,
                    geom,
                )])
            };
            let sides = [ShellId::from_raw(0); 2];
            let rec = FaceRecord::new(surface.clone(), sides, (0..n).map(|_| one()).collect());
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut purse = Purse::new(&mut budget, &stop);
            let mut m = Meter::<true>::new(&mut purse);
            let before = evaluated();
            if let Some(turned) = surface.turned() {
                let _ = revolved_flux(&rec, turned, Vec3::ZERO, level, &mut m);
            } else {
                let rule = Rule(level.rules[0]);
                let _ = super::curved_flux(&rec, Vec3::ZERO, rule, level, &mut m);
            }
            assert!(matches!(m.settled(), Err(FinishCause::Exhausted(_))));
            evaluated() - before
        };
        let (net, ball) = (
            Surface::Nurbs(Arc::new(net)),
            Surface::Sphere(ball.unwrap()),
        );
        let (spline, line) = (Curve2::Nurbs(Arc::new(spline)), Curve2::Line(line.unwrap()));
        // (the loops and uses once and eight knots; the loops and uses twice)
        for (surface, entries) in [(&net, 2 * n + 1 + 8), (&ball, 2 * (2 * n + 1))] {
            let whole = entries.div_ceil(READ_PER_UNIT);
            let grant = whole as u64;
            assert_eq!(run(surface, &spline, grant - 1), 0);
            assert_eq!(run(surface, &spline, grant), 0);
            assert_eq!(run(surface, &spline, grant + 1), 1);
            let rest = whole * READ_PER_UNIT - entries;
            assert_eq!(run(surface, &line, grant - 1), 0);
            assert_eq!(run(surface, &line, grant), rest / READS_A_POINT);
        }
    }

    /// The loops of a face are paid for before the uses in them are counted, at each visit, and a stop
    /// or a short budget ends the count on the way: a face of many loops alone, and three of them
    /// where each is visited again for each plane.
    #[test]
    fn many_loops_are_paid_for_at_each_visit() {
        use crate::content::BLOCK;
        use crate::id::EdgeId;
        use crate::record::{EdgeUse, LoopRecord};

        type Read<'a> = &'a dyn Fn(&mut Meter<'_, '_, true>);

        let n = 2 * BLOCK + 5;
        let run = |read: Read<'_>, limit: u64, looks: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut purse = Purse::new(&mut budget, &stop).stopped_after(looks);
            let settled = {
                let mut m = Meter::new(&mut purse);
                read(&mut m);
                m.settled()
            };
            let left = purse.looks_left().unwrap();
            (settled, budget.used(), looks - left)
        };
        let plane = || Surface::Plane(scx_surface::Plane::new(Frame::WORLD));

        let shell = ShellId::from_raw(0);
        let dot = || {
            let at = UseGeom::Point(Point2::ORIGIN);
            LoopRecord::new(vec![EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, at)])
        };
        let rec = FaceRecord::new(plane(), [shell; 2], (0..n).map(|_| dot()).collect());
        let face = |m: &mut Meter<'_, '_, true>| {
            let _ = m.face(&rec);
        };
        let all = (2 * n + 1).div_ceil(READ_PER_UNIT) as u64;
        // (a block of loops, another, the last five, then the uses)
        assert_eq!(run(&face, u64::MAX, 100), (Ok(()), all, 4));
        assert_eq!(run(&face, all, 100).0, Ok(()));
        let block = (BLOCK / READ_PER_UNIT) as u64;
        for (looks, used) in [(0, 0), (1, block), (2, 2 * block), (3, 2 * block + 1)] {
            let (settled, paid, _) = run(&face, all, looks);
            assert!(matches!(settled, Err(FinishCause::Stopped(_))), "{looks}");
            assert_eq!(paid, used);
        }
        for limit in [0, block - 1, 2 * block, all - 1] {
            let settled = run(&face, limit, 100).0;
            assert!(matches!(settled, Err(FinishCause::Exhausted(_))), "{limit}");
        }

        let (body, _) = cone_ring(true, 0.0, 0.0);
        // The integrals over a face go through its loops too, though nothing is integrated here.
        let ball = scx_surface::Sphere::new(
            Frame::WORLD,
            scx_num::units::Length::from_mm(1.0),
            Sense::Forward,
        );
        let dots = (0..n).map(|_| dot()).collect();
        let round = FaceRecord::new(Surface::Sphere(ball.unwrap()), [shell; 2], dots);
        let empty = (0..n).map(|_| LoopRecord::new(vec![])).collect();
        let flat = FaceRecord::new(plane(), [shell; 2], empty);
        let (t, level) = (body.tables(), LEVELS[0]);
        let along_loops = |m: &mut Meter<'_, '_, true>| {
            let turned = round.surface.turned().unwrap();
            let _ = revolved_flux(&round, turned, Vec3::ZERO, level, m);
        };
        let over_net = |m: &mut Meter<'_, '_, true>| {
            let _ = super::curved_flux(&round, Vec3::ZERO, Rule(level.rules[0]), level, m);
        };
        let over_plane = |m: &mut Meter<'_, '_, true>| {
            let _ = plane_flux(t, &flat, Vec3::ZERO, level, m);
        };
        let reads: [(Read<'_>, usize); 3] =
            [(&along_loops, 4 * n), (&over_net, 2 * n), (&over_plane, n)];
        for (read, entries) in reads {
            let (settled, used, looks) = run(read, u64::MAX, usize::MAX);
            assert_eq!(settled, Ok(()));
            assert!(used >= (entries / READ_PER_UNIT) as u64, "{used}");
            assert_eq!(run(read, used, usize::MAX).0, Ok(()));
            let short = run(read, used - 1, usize::MAX).0;
            assert!(matches!(short, Err(FinishCause::Exhausted(_))));
            for end in 0..looks {
                let settled = run(read, used, end).0;
                assert!(matches!(settled, Err(FinishCause::Stopped(_))), "{end}");
            }
        }

        // Empty loops: nothing but their number is in the price.
        let mut draft = body.edit();
        let parts: Vec<_> = (0..3)
            .map(|_| {
                let loops = (0..n).map(|_| LoopRecord::new(vec![])).collect();
                let rec = FaceRecord::new(plane(), [shell; 2], loops);
                (draft.add_face(rec).unwrap(), FaceSide::Front)
            })
            .collect();
        let t = draft.tables();
        let corner = |m: &mut Meter<'_, '_, true>| {
            let _ = corner_support(t, &parts, m);
        };
        let (settled, used, looks) = run(&corner, u64::MAX, usize::MAX);
        assert_eq!(settled, Ok(()));
        assert!(used >= (6 * n / READ_PER_UNIT) as u64, "{used}");
        assert_eq!(run(&corner, used, usize::MAX).0, Ok(()));
        for end in 0..looks {
            let settled = run(&corner, used, end).0;
            assert!(matches!(settled, Err(FinishCause::Stopped(_))), "{end}");
        }
        for limit in (0..used).step_by(61).chain([used - 1]) {
            let settled = run(&corner, limit, usize::MAX).0;
            assert!(matches!(settled, Err(FinishCause::Exhausted(_))), "{limit}");
        }
    }

    #[test]
    fn a_point_loop_does_not_bring_the_trim_hull_into_the_net() {
        use crate::id::EdgeId;
        use crate::record::{EdgeUse, LoopRecord};
        use scx_curve::Line2;
        use scx_num::extent1d::Extent1d;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let grid = Net::new(
            2,
            2,
            vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]],
        )
        .unwrap();
        let net = std::sync::Arc::new(NurbsSurface::new(k.clone(), k, grid, None).unwrap());
        for x in [0.25, 1. + 1e-8] {
            let outer = LoopRecord::new(
                [
                    ((x, 0.25), (1., 0.)),
                    ((x + 0.5, 0.25), (0., 1.)),
                    ((x + 0.5, 0.75), (-1., 0.)),
                    ((x, 0.75), (0., -1.)),
                ]
                .into_iter()
                .zip(0..)
                .map(|(((u, v), (du, dv)), i)| {
                    let line = Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap();
                    EdgeUse::new(
                        EdgeId::from_raw(i),
                        Sense::Forward,
                        UseGeom::Pcurve {
                            curve: Curve2::Line(line),
                            interval: Extent1d::new(0., 0.5).unwrap(),
                        },
                    )
                })
                .collect(),
            );
            let point = LoopRecord::new(vec![EdgeUse::new(
                EdgeId::from_raw(4),
                Sense::Forward,
                UseGeom::Point(Point2::new(0.5, 0.5)),
            )]);
            for loops in [vec![point.clone(), outer.clone()], vec![outer, point]] {
                let rec = FaceRecord::new(
                    Surface::Nurbs(net.clone()),
                    [ShellId::from_raw(0); 2],
                    loops,
                );
                assert_eq!(contained(&rec, &net), x < 1.);
                let hull = Boundary::of(&rec).uv_box().unwrap();
                assert_eq!(hull.min().x <= 1., x < 1.);
            }
        }
    }

    #[test]
    fn a_thin_ring_keeps_its_side_across_frames_seams_and_moves() {
        use crate::{Document, FinishCause};
        use scx_num::math::Affine;

        let doc = Document::default();
        let x = Vec3::new(0.6, 0.8, 0.0);
        let y = Vec3::new(-0.224, 0.168, 0.96);
        let z = Vec3::new(0.768, -0.576, 0.28);
        let far = Point3::new(1e5, -2e5, 5e4);
        // Integrate the annulus of width gap - 0.75 z over its height.
        let (r, gap) = (30_000.0, 2e-5);
        let exact = core::f64::consts::PI * gap * gap * (r - 2.0 * gap / 3.0) / 0.75;
        for apex in [false, true] {
            for (a, b) in [(0.0, 0.0), (0.6131, 0.6131), (0.0, 0.6131), (0.6131, 0.0)] {
                let (ring, inner) = cone_ring(apex, a, b);
                for motion in [
                    None,
                    Some(Affine::from_axes(x, y, z, Point3::ORIGIN)),
                    Some(Affine::translation(far.to_vec())),
                    Some(Affine::from_axes(x, y, z, far)),
                ] {
                    let mut moved = ring.edit();
                    if let Some(map) = motion {
                        moved.transform(&map, &doc).unwrap();
                    }
                    let body = moved.finish(&doc).unwrap().0;
                    let t = body.tables();
                    let faces = shell_faces(t);
                    let m = measure(t, faces.get(inner).unwrap(), LEVELS[0]).unwrap();
                    assert!(m.error > 0.0 && m.error.is_finite(), "{m:?}");
                    assert!((m.volume - exact).abs() <= m.error, "{m:?}");
                    assert!(matches!(m.verdict, Verdict::Positive), "{m:?}");
                    let mut inverted = body.edit();
                    for f in body.faces() {
                        inverted.face_mut(f.id()).unwrap().sides.swap(0, 1);
                    }
                    let err = inverted.finish_checking_all(&doc).unwrap_err();
                    assert!(
                        matches!(
                            err.cause,
                            FinishCause::Orientation(OrientationCause::Inward { .. })
                        ),
                        "{err}"
                    );
                }
            }
        }
    }

    /// Moving just the origin of the wall along its axis must not turn a
    /// short cylinder into an undecided one, even with two planar caps.
    #[test]
    fn a_cylinder_keeps_its_side_with_a_distant_wall_frame() {
        use crate::{Document, Draft, EdgeGeom, FinishCause, ShellRecord, VertexRecord};
        use Sense::{Forward, Reversed};
        use core::f64::consts::{PI, TAU};
        use scx_curve::{Circle, Line};
        use scx_num::budget::{Budget, Stop};
        use scx_num::cert::Proofs;
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Length;
        use scx_surface::{Cylinder, Plane};

        let doc = Document::default();
        for (r, h, by) in [(1.0, 0.001, 1e6), (2.0, 10.0, 1e9)] {
            let mut d = Draft::new();
            let solid = d.add_region(true).unwrap();
            let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
            let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
            let frame =
                |z, up| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z * up, Vec3::X).unwrap();
            let point = |z| Point3::new(r, 0.0, z);
            let bottom = d.add_vertex(VertexRecord::new(point(0.0))).unwrap();
            let top = d.add_vertex(VertexRecord::new(point(h))).unwrap();
            let mut edge = |curve, end, ends| {
                let interval = Extent1d::new(0.0, end).unwrap();
                d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                    .unwrap()
            };
            let radius = Length::from_mm(r);
            let rim = |z| Curve::Circle(Circle::new(frame(z, 1.0), radius, Forward).unwrap());
            let low = edge(rim(0.0), TAU, [bottom, bottom]);
            let high = edge(rim(h), TAU, [top, top]);
            let line = Curve::Line(Line::new(point(0.0), Vec3::Z * h).unwrap());
            let seam = edge(line, 1.0, [bottom, top]);
            let wall = Surface::Cylinder(Cylinder::new(frame(by, 1.0), radius, Forward).unwrap());
            let around = vec![
                (low, Forward),
                (seam, Forward),
                (high, Reversed),
                (seam, Reversed),
            ];
            for (surface, uses) in [
                (wall, around),
                (
                    Surface::Plane(Plane::new(frame(0.0, -1.0))),
                    vec![(low, Reversed)],
                ),
                (
                    Surface::Plane(Plane::new(frame(h, 1.0))),
                    vec![(high, Forward)],
                ),
            ] {
                let (loops, _) = d
                    .fitted_loops(
                        &surface,
                        &[uses],
                        &[],
                        &doc,
                        Proofs::Prove,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                d.add_face(FaceRecord::new(surface, [outer, inner], loops))
                    .unwrap();
            }
            let body = d.finish(&doc).unwrap().0;
            let t = body.tables();
            let faces = shell_faces(t);
            let parts = faces.get(inner).unwrap();
            let m = measure(t, parts, LEVELS[0]).unwrap();
            let exact = PI * r * r * h;
            assert!(m.error > 0.0 && SAFETY * m.error < exact, "{m:?}");
            assert!((m.volume - exact).abs() <= m.error, "{m:?}");
            assert!(matches!(m.verdict, Verdict::Positive), "{m:?}");
            // Check the geometric fallback independently of the integral.
            assert_eq!(cap_support(t, parts, h.max(2.0 * r)), Some(true));
            let mut inverted = body.edit();
            for f in body.faces() {
                inverted.face_mut(f.id()).unwrap().sides.swap(0, 1);
            }
            let err = inverted.finish_checking_all(&doc).unwrap_err();
            assert!(
                matches!(
                    err.cause,
                    FinishCause::Orientation(OrientationCause::Inward { .. })
                ),
                "{err}"
            );
        }
    }

    /// A plane between the rims must not become a support from just one
    /// vertex. Ask the support predicate alone on that deliberately bad cap.
    #[test]
    fn a_wall_crossing_the_cap_has_no_support_there() {
        let (body, inner) = cone_ring(true, 0.0, 0.0);
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let mut draft = body.edit();
        let shifted = Frame::new(Point3::new(0.0, 0.0, 1e-5), Vec3::Z, Vec3::X).unwrap();
        draft.face_mut(cap).unwrap().surface = Surface::Plane(scx_surface::Plane::new(shifted));
        let t = draft.tables();
        let faces = shell_faces(t);
        assert!(cap_support(t, faces.get(inner).unwrap(), 60_000.0).is_none());
    }

    /// The bore of a thin ring whose cap is a wall that crosses the bore: a cylinder or a cone
    /// about an axis square to the bore's, all its rim outside the bore. It is material inside the
    /// bore, which is then no support, whatever the order of the faces; a wall about the bore's
    /// own axis leaves it one.
    #[test]
    fn a_bore_closed_by_a_wall_across_it_is_no_support() {
        use scx_num::units::Length;
        use scx_surface::{Cone, Cylinder};

        let (body, inner) = cone_ring(true, 0.0, 0.0);
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let across = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let mm = Length::from_mm;
        // The plane's trims, a disc of 30,000 about the origin, are the wall's chart here: its
        // heights are within 30,000 of the origin, its radius over twice that.
        let drum = |at, sense| Surface::Cylinder(Cylinder::new(at, mm(70_000.0), sense).unwrap());
        let lean = |at, sense| Surface::Cone(Cone::new(at, mm(70_000.0), 1e-3, sense).unwrap());
        let asked = |surface: Surface, swap: bool| {
            let mut draft = body.edit();
            draft.face_mut(cap).unwrap().surface = surface.clone();
            if swap {
                for f in body.faces() {
                    draft.face_mut(f.id()).unwrap().sides.swap(0, 1);
                }
            }
            let t = draft.tables();
            let faces = shell_faces(t);
            let parts = faces.get(inner).unwrap().to_vec();
            assert_eq!(parts.len(), 3);
            let said = [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ]
            .map(|o| bore_support(t, &o.map(|i| *parts.get(i).unwrap()), 60_000.0));
            assert!(said.iter().all(|x| *x == said[0]), "{surface:?}: {said:?}");
            said[0]
        };
        for (sense, swap) in [Sense::Forward, Sense::Reversed]
            .into_iter()
            .flat_map(|s| [(s, false), (s, true)])
        {
            let forward = sense == Sense::Forward;
            // No cylinder but the bore: nothing is left to stand on.
            assert_eq!(asked(lean(across, sense), swap), None);
            // The drum has the whole shell inside it and says the side, not the bore.
            assert_eq!(asked(drum(across, sense), swap), Some(forward == swap));
            // About the bore's own axis the bore has the shell outside it, whatever the cap.
            assert_eq!(asked(lean(Frame::WORLD, sense), swap), Some(!swap));
        }
    }

    #[test]
    fn a_volume_within_its_error_is_undecided_by_name() {
        // Volume 1 with error 0.5: four times the error is over it; 1 with 0.1 is clear.
        assert!(matches!(decide(1.0, 0.5, 10.0, 1e-9), Verdict::Unknown));
        assert!(matches!(decide(-1.0, 0.5, 10.0, 1e-9), Verdict::Unknown));
        assert!(matches!(decide(1.0, 0.1, 10.0, 1e-9), Verdict::Positive));
        assert!(matches!(decide(-1.0, 0.1, 10.0, 1e-9), Verdict::Negative));
        // Nothing enclosed to the arithmetic's precision is flat, not undecided.
        assert!(matches!(decide(1e-13, 1e-13, 10.0, 1e-9), Verdict::Flat));
        // A value that is not a number cannot be a side.
        assert!(matches!(decide(f64::NAN, 0.0, 1.0, 1e-9), Verdict::Unknown));
        let cause = OrientationCause::Undecided {
            shell: ShellId::from_raw(0),
            volume: 1.0,
            error: 0.5,
        };
        assert_eq!(cause.name(), "orientation_undecided");
    }

    /// Row PF7877: a sheet 100 square with a bump 1 high that the samples of its offset's fit
    /// missed, moved 1 up. Its net is flat at 1 and states a rounding, and the face reaches 1.37:
    /// its range along `z` holds that by the face's own box and, asked without one, by the
    /// fallback, which was the net's hull and the estimate.
    #[test]
    fn a_sampled_offsets_range_holds_what_its_samples_missed() {
        use crate::id::EdgeId;
        use crate::record::{EdgeUse, LoopRecord};
        use scx_curve::Line2;
        use scx_num::budget::{Budget, Stop};
        use scx_num::cert::Proofs;
        use scx_num::extent1d::Extent1d;
        use scx_num::extent2d::Extent2d;
        use scx_num::units::Length;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::{Offset, Procedural, WholeBox};
        // one span but for six knots about 0.275, between the fit's samples: control point 5
        // acts there alone
        let mut knots = vec![0.0; 5];
        knots.extend([0.23, 0.25, 0.265, 0.285, 0.30, 0.32]);
        knots.extend([1.0; 5]);
        let k = || KnotVector::new(4, knots.clone()).unwrap();
        let n = k().point_count();
        let at = |i: usize| 25.0 * knots[i + 1..i + 5].iter().sum::<f64>();
        let points = (0..n)
            .flat_map(|i| (0..n).map(move |j| (i, j)))
            .map(|(i, j)| [at(i), at(j), if (i, j) == (5, 5) { 1.0 } else { 0.0 }])
            .collect();
        let base = NurbsSurface::new(k(), k(), Net::new(n, n, points).unwrap(), None).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let moved = Offset::regular_on(
            Surface::Nurbs(std::sync::Arc::new(base)),
            Length::from_mm(1.0),
            whole,
            (whole, &WholeBox),
            (1e-5, Proofs::Sample),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let p = Procedural::new(moved).unwrap();
        assert!(p.pad_is_estimate() && p.bound() < 1e-5, "{}", p.bound());
        let surface = Surface::Procedural(std::sync::Arc::new(p));
        let high = surface.point(Point2::new(0.275, 0.275)).z;
        assert!(high > 1.3, "{high}");
        // the face over the middle 0.8 of the sheet each way
        let (a, b) = (0.1, 0.9);
        let uses = [
            ((a, a), (1.0, 0.0)),
            ((b, a), (0.0, 1.0)),
            ((b, b), (-1.0, 0.0)),
            ((a, b), (0.0, -1.0)),
        ]
        .into_iter()
        .zip(0..)
        .map(|(((u, v), (du, dv)), i)| {
            let line = Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0.0, b - a).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(i), Sense::Forward, geom)
        })
        .collect();
        let shell = ShellId::from_raw(0);
        let rec = FaceRecord::new(surface, [shell, shell], vec![LoopRecord::new(uses)]);
        for (what, range) in [
            ("alone", face_bound(&rec, Vec3::Z)),
            ("by the box", face_range(&rec, Vec3::Z)),
        ] {
            let Range { lo, hi, .. } = range.unwrap();
            assert!(lo <= 1.0 && high <= hi, "{what}: {lo} {hi}");
            assert!(lo > -2.0 && hi < 4.0, "{what}: {lo} {hi}");
        }
    }

    /// A wall 1 wide over a profile of 40 even spans and, about a hairpin a hundredth of a unit wide
    /// at 0.37, forty more shrinking to 2^-20. The last level's two rules agree on its flux and hold
    /// the integral taken span by span here (each span's integrand is a polynomial of degree 5 there);
    /// the level before it, of 96 even pieces, misses by more than the hairpin's own share.
    #[test]
    fn the_last_level_reads_a_net_of_uneven_spans() {
        use crate::id::EdgeId;
        use crate::record::{EdgeUse, LoopRecord};
        use scx_curve::Line2;
        use scx_num::extent1d::Extent1d;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net as Points, NurbsSurface};
        let turn = 0.37;
        let mut inner: Vec<f64> = (1..40).map(|i| f64::from(i) / 40.0).collect();
        let mut off = 1.0 / 64.0;
        for _ in 6..=20 {
            inner.extend([turn - off, turn + off]);
            off /= 2.0;
        }
        inner.push(turn);
        inner.sort_by(f64::total_cmp);
        let spans: Vec<f64> = [&[0.0][..], &inner, &[1.0]].concat();
        let knots = [&[0.0; 4][..], &inner, &[1.0; 4]].concat();
        let along = KnotVector::new(3, knots.clone()).unwrap();
        let n = along.point_count();
        let points = (0..2)
            .flat_map(|x| (0..n).map(move |j| (x, j)))
            .map(|(x, j)| {
                let at = knots[j + 1..j + 4].iter().sum::<f64>() / 3.0;
                let up = if at < turn { 0.0 } else { 0.01 };
                [f64::from(x), 100.0 * (turn - (at - turn).abs()), up]
            })
            .collect();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Points::new(2, n, points).unwrap();
        let surface = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(across, along, net, None).unwrap(),
        ));
        let c = Vec3::new(0.5, 20.0, 3.0);
        let mut want = 0.0;
        for w in spans.windows(2) {
            want += gauss(Rule(GAUSS4), w[0], w[1], |v| {
                let jet = surface.jet::<1>(Point2::new(0.5, v), [Approach::Above; 2]);
                let normal = jet.get(1, 0)?.cross(jet.get(0, 1)?);
                Some((jet.point() - c).dot(normal))
            })
            .unwrap();
        }
        let corners = [
            ((0.0, 0.0), (1.0, 0.0)),
            ((1.0, 0.0), (0.0, 1.0)),
            ((1.0, 1.0), (-1.0, 0.0)),
            ((0.0, 1.0), (0.0, -1.0)),
        ];
        let uses = corners.into_iter().zip(0..).map(|(((u, v), (du, dv)), i)| {
            let line = Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(i), Sense::Forward, geom)
        });
        let shell = ShellId::from_raw(0);
        let rec = FaceRecord::new(
            surface,
            [shell, shell],
            vec![LoopRecord::new(uses.collect())],
        );
        let read = |level: Level| {
            level
                .rules
                .map(|r| curved_flux(&rec, c, Rule(r), level).unwrap())
        };
        let [coarse, fine] = read(LEVELS[4]);
        assert!((coarse - fine).abs() < 1e-10, "{coarse} {fine}");
        assert!((fine - want).abs() < 1e-10, "{fine}, want {want}");
        let [_, even] = read(LEVELS[3]);
        assert!((even - want).abs() > 1e-6, "{even}, want {want}");
        // Every end of a piece of the level before is one of the last's.
        let net = net_of(&rec.surface);
        assert!(net.has_more_knots());
        let UseGeom::Pcurve { curve, interval } = &rec.loops[0].uses[1].geom else {
            panic!("a pcurve");
        };
        let ends = |level| {
            let pieces = panels(curve, interval.min(), interval.max(), Some(&net), level);
            assert!(pieces.windows(2).all(|w| w[0].1 == w[1].0));
            assert!(pieces.iter().all(|p| p.0 < p.1));
            pieces.iter().map(|p| p.1).collect::<Vec<_>>()
        };
        let (before, last) = (ends(LEVELS[3]), ends(LEVELS[4]));
        assert!(before.iter().all(|e| last.contains(e)));
        assert!(last.len() > before.len());
    }

    /// A point of a net comes to an eighth of a unit up to degree 3 both ways, and to more with each
    /// degree past it: 1 / 4 + 1 / 16 at 5 by 5, and eight units at 31, the highest, by 31.
    #[test]
    fn a_point_of_a_net_costs_more_past_degree_three() {
        use scx_nurbs::{KnotVector, MAX_DEGREE};
        use scx_nurbs_surface::{Net as Points, NurbsSurface};
        let reads = |p: usize, q: usize| {
            let [u, v] = [p, q].map(|n| {
                let knots = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
                KnotVector::new(n, knots).unwrap()
            });
            let points = (0..=p)
                .flat_map(|i| (0..=q).map(move |j| [i as f64, j as f64, 0.0]))
                .collect();
            let net = Points::new(p + 1, q + 1, points).unwrap();
            let net = NurbsSurface::new(u, v, net, None).unwrap();
            jet_reads(&Surface::Nurbs(std::sync::Arc::new(net)))
        };
        for (p, q) in [(1, 1), (1, 3), (3, 1), (2, 2), (3, 3)] {
            assert_eq!(reads(p, q), READ_PER_UNIT / JETS_A_UNIT, "{p} by {q}");
        }
        assert_eq!(MAX_DEGREE, 31);
        let past = [(3, 5), (5, 3), (5, 5), (1, 31), (31, 1), (31, 31)];
        assert_eq!(past.map(|(p, q)| reads(p, q)), [3, 5, 5, 8, 128, 128]);
    }

    /// A face with no knots to add is read at the last level to the bit as at the level before: a
    /// patch of a torus, and a net of one span. A shell of such faces alone does not reach it.
    #[test]
    fn a_face_with_no_knots_to_add_is_read_as_before() {
        use scx_curve::Line2;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net as Points, NurbsSurface};
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..9)
            .map(|k| [f64::from(k / 3), f64::from(k % 3), f64::from(k % 2)])
            .collect();
        let net = NurbsSurface::new(knots(), knots(), Points::new(3, 3, points).unwrap(), None);
        let torus = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        );
        for surface in [
            Surface::Nurbs(std::sync::Arc::new(net.unwrap())),
            Surface::Torus(torus.unwrap()),
        ] {
            assert!(!net_of(&surface).has_more_knots());
            let sides = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
            let along = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];
            let uses = sides.into_iter().zip(along).zip(0..);
            let uses = uses.map(|(((u, v), (du, dv)), i)| {
                let geom = UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                crate::record::EdgeUse::new(crate::id::EdgeId::from_raw(i), Sense::Forward, geom)
            });
            let lp = crate::record::LoopRecord::new(uses.collect());
            let rec = FaceRecord::new(surface, [ShellId::from_raw(0); 2], vec![lp]);
            let c = Vec3::new(0.5, 2.0, 3.0);
            for r in LEVELS[4].rules {
                let read = |level| curved_flux(&rec, c, Rule(r), level).unwrap();
                assert_eq!(read(LEVELS[3]).to_bits(), read(LEVELS[4]).to_bits());
            }
        }
    }
}
