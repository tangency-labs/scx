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
//! - Any other face is integrated by a Gauss rule, panelled at the surface's breaks (arc
//!   joins, knots) and at most a quarter turn, once with 4 points and once with 6. The two
//!   agree to the rule's accuracy where the face is smooth; their difference, summed over
//!   the shell, is the error the sign has to clear (four times over).
//!
//! Not judged: a shell with a wire, a lone vertex or a face on both sides (no enclosed
//! volume), a region with such a shell, and whether the shell meets itself.

use std::collections::BTreeMap;

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, Turned};

use super::{Sel, ShellFaces, shell_faces};
use crate::boundary::{Boundary, UvSide};
use crate::cells::{FaceCell, SurfaceBox};
use crate::finish::OrientationCause;
use crate::id::{RegionId, ShellId};
use crate::record::{EdgeShape, FaceRecord, FaceSide, UseGeom};
use crate::tables::Tables;

type Half = &'static [(f64, f64)];

/// A Gauss rule, by its half.
#[derive(Clone, Copy)]
struct Rule(Half);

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
}

/// A value and the difference of the two rules that made it.
#[derive(Debug, Clone, Copy)]
struct Estimate {
    value: f64,
    error: f64,
}

/// Checks the closed shells of the regions the selected shells belong to.
pub(super) fn check(t: &Tables, shells: Sel<'_, ShellId>) -> Result<(), OrientationCause> {
    let wanted = |s: ShellId| match shells {
        Sel::All => true,
        Sel::Only(list) => list.binary_search(&s).is_ok(),
    };
    if matches!(shells, Sel::Only([])) {
        return Ok(());
    }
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
    for (region, ids) in regions {
        let mut measured: Vec<(ShellId, Measured)> = Vec::with_capacity(ids.len());
        let mut judged = true;
        for &id in &ids {
            let Some(m) = shell_measured(t, &faces, id) else {
                judged = false;
                break;
            };
            measured.push((id, m));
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
                        return Err(OrientationCause::Inward {
                            shell: entry.0,
                            region,
                            volume: reported(t, &faces, entry),
                        });
                    }
                    Verdict::Unknown => return Err(undecided(entry)),
                }
            }
        } else if !measured
            .iter()
            .any(|(_, m)| matches!(m.verdict, Verdict::Positive | Verdict::Flat))
        {
            if let Some(cause) = measured.iter().find_map(unknown) {
                return Err(cause);
            }
            if let Some((shell, m)) = measured.first() {
                return Err(OrientationCause::Inward {
                    shell: *shell,
                    region,
                    volume: reported(t, &faces, &(*shell, *m)),
                });
            }
        }
    }
    Ok(())
}

/// The closed shell's side, by a support plane, an extreme point or the volume (in that
/// order); `None` when the shell is not closed or a face has it on both sides.
fn shell_measured(t: &Tables, faces: &ShellFaces, id: ShellId) -> Option<Measured> {
    let closed = t
        .shells
        .get(id)
        .is_some_and(|s| s.wires.is_empty() && s.lone_vertices.is_empty());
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
    let tried = support(t, parts).or_else(|| (!exact).then(|| extreme(t, parts)).flatten());
    let result = tried.map(|positive| Measured {
        volume: f64::NAN,
        error: 0.0,
        verdict: if positive {
            Verdict::Positive
        } else {
            Verdict::Negative
        },
    });
    result.or_else(|| volume_of(t, parts))
}

/// For each shell of `ids`, whether it is closed and encloses a positive volume on its
/// region's side (a solid's material shell), as the orientation check decides it:
/// `Some(false)` for a negative one, `None` when it is not closed, has no volume to the
/// arithmetic's precision, or the rules cannot decide it.
pub(crate) fn shells_enclose(t: &Tables, ids: &[ShellId]) -> Vec<Option<bool>> {
    let faces = shell_faces(t);
    ids.iter()
        .map(|&id| match shell_measured(t, &faces, id)?.verdict {
            Verdict::Positive => Some(true),
            Verdict::Negative => Some(false),
            Verdict::Flat | Verdict::Unknown => None,
        })
        .collect()
}

/// The volume of a measured shell, found now if the shell's side was decided without it.
fn reported(t: &Tables, faces: &ShellFaces, (shell, m): &(ShellId, Measured)) -> f64 {
    if m.volume.is_finite() {
        return m.volume;
    }
    faces
        .get(*shell)
        .and_then(|parts| volume_of(t, parts))
        .map_or(f64::NAN, |m| m.volume)
}

/// The shell's volume by the quadrature, tried at each level in turn until one decides. A level that
/// adds knots is for a shell with a net that has some to add: any other would be read as before.
fn volume_of(t: &Tables, parts: &[(crate::id::FaceId, FaceSide)]) -> Option<Measured> {
    let mut result = None;
    for &level in &LEVELS {
        if level.knots > 0 {
            let more = |face| Some(Net::new(&t.faces.get(face)?.surface).has_more_knots());
            if !parts.iter().any(|&(face, _)| more(face) == Some(true)) {
                break;
            }
        }
        let m = measure(t, parts, level)?;
        let decided = !matches!(m.verdict, Verdict::Unknown);
        result = Some(m);
        if decided {
            break;
        }
    }
    result
}

/// Whether the shell's volume is positive, decided by a support plane: a planar face whose
/// plane has the whole shell on one side of it (every face's range of the distance to the
/// plane, enclosed by interval arithmetic over its region's uv extent, on one side). The
/// body then lies on that side and the face's outward direction is the other, so the sign
/// is whether the shell's normal away from its region points that way. `None` when no
/// planar face of the shell is such a plane.
fn support(t: &Tables, parts: &[(crate::id::FaceId, FaceSide)]) -> Option<bool> {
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
        let (o, x, y) = plane_axes(plane);
        let n = x.cross(y);
        let k = o.dot(n);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut enclosed = true;
        for &(g, _) in parts {
            let range = t.faces.get(g).and_then(|r| face_range(r, n));
            let Some((rlo, rhi)) = range else {
                enclosed = false;
                break;
            };
            lo = lo.min(rlo);
            hi = hi.max(rhi);
        }
        if !enclosed {
            continue;
        }
        let eps = 1e-9 * (hi - lo).abs().max(k.abs()).max(1e-3);
        // Below or above, and clear of being flat.
        let outward = if hi <= k + eps && lo < k - 1e3 * eps {
            1.0
        } else if lo >= k - eps && hi > k + 1e3 * eps {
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
fn extreme(t: &Tables, parts: &[(crate::id::FaceId, FaceSide)]) -> Option<bool> {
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
            let (_, hi) = t.faces.get(g).and_then(|r| match r.surface {
                Surface::Nurbs(_) => face_bound(r, d),
                _ => face_range(r, d),
            })?;
            top = top.max(hi);
        }
        for &(f, side) in parts {
            let rec = t.faces.get(f)?;
            let Surface::Nurbs(net) = &rec.surface else {
                continue;
            };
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
                for &(j, v) in &vs {
                    let Some(p) = net.points().get(i, j) else {
                        continue;
                    };
                    if d.x * p[0] + d.y * p[1] + d.z * p[2] < top {
                        continue;
                    }
                    if let Some(along) = normal_along(rec, Point2::new(u, v), d) {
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
fn normal_along(rec: &FaceRecord, uv: Point2, d: Vec3) -> Option<f64> {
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
    (Boundary::of(rec).side(rec, uv) == Some(UvSide::Inside)).then_some(sign)
}

/// A range holding `n . x` over the face: a plane's from its uv box, any other's from the
/// face's cached [`SurfaceBox`] (the box the queries use, kept with the record, so a check
/// pays for it once per face), else as [`face_bound`].
fn face_range(rec: &FaceRecord, n: Vec3) -> Option<(f64, f64)> {
    if !matches!(rec.surface, Surface::Plane(_))
        && let Some(b) = SurfaceBox::of(rec).get()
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
        let (rlo, rhi) = (x.0 + y.0 + z.0, x.1 + y.1 + z.1);
        let slack = 1e-12 * (x.0.abs() + x.1.abs() + y.0.abs() + y.1.abs() + z.0.abs() + z.1.abs());
        if (rlo - slack).is_finite() && (rhi + slack).is_finite() {
            return Some((rlo - slack, rhi + slack));
        }
    }
    face_bound(rec, n)
}

/// [`face_range`] without the cached box: a net's by its control points (the surface lies
/// in their hull while the weights are positive, and the whole net bounds every trim of
/// it), a procedural surface's widened by its bound where that is one, a plane's affine range over the
/// region's uv box, any other kind's by interval arithmetic over that box.
fn face_bound(rec: &FaceRecord, n: Vec3) -> Option<(f64, f64)> {
    let hull = |net: &scx_nurbs_surface::NurbsSurface<3>, slack: f64| {
        if net
            .weights()
            .is_some_and(|w| w.points().iter().any(|&x| x <= 0.0))
        {
            return None;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in net.points().points() {
            let d = n.x * p[0] + n.y * p[1] + n.z * p[2];
            lo = lo.min(d);
            hi = hi.max(d);
        }
        let slack = slack * n.length();
        (lo.is_finite() && hi.is_finite()).then_some((lo - slack, hi + slack))
    };
    match &rec.surface {
        Surface::Nurbs(net) => hull(net, 0.0),
        // a net that states an estimate holds nothing between its samples (row PF7877)
        Surface::Procedural(p) if !p.pad_is_estimate() => hull(p.net(), p.bound()),
        // A plane is affine in uv: its range over a box is at the box's corners.
        Surface::Plane(plane) => {
            let e = enclosing(rec)?;
            let (o, x, y) = plane_axes(plane);
            let (d0, du, dv) = (o.dot(n), x.dot(n), y.dot(n));
            let (ui, vi) = (e.x_interval(), e.y_interval());
            let (a, b) = (du * ui.min(), du * ui.max());
            let (c, d) = (dv * vi.min(), dv * vi.max());
            let slack = 1e-12 * (d0.abs() + a.abs().max(b.abs()) + c.abs().max(d.abs()));
            Some((
                d0 + a.min(b) + c.min(d) - slack,
                d0 + a.max(b) + c.max(d) + slack,
            ))
        }
        surface => {
            let r = surface.range_along(n, enclosing(rec)?)?;
            Some((r.lo, r.hi))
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
fn enclosing(rec: &FaceRecord) -> Option<scx_num::extent2d::Extent2d> {
    let e = rec.uv_extent()?;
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

/// The volume `parts` (a shell's face sides) enclose, its error and verdict; `None` when the
/// shell is not one this check judges (a face on both sides).
fn measure(t: &Tables, parts: &[(crate::id::FaceId, FaceSide)], level: Level) -> Option<Measured> {
    let mut sum = [0.0_f64; 3];
    let mut count = 0.0;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &(face, _) in parts {
        let rec = t.faces.get(face)?;
        if rec.sides[0] == rec.sides[1] {
            return None;
        }
        for u in rec.loops.iter().flat_map(|l| &l.uses) {
            let edge = t.edges.get(u.edge)?;
            let p = t.vertices.get(edge.ends[0])?.point;
            sum[0] += p.x;
            sum[1] += p.y;
            sum[2] += p.z;
            count += 1.0;
            for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
            }
        }
    }
    if count == 0.0 {
        return None;
    }
    let c = Vec3::new(sum[0] / count, sum[1] / count, sum[2] / count);
    let reach = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| h - l)
        .fold(0.0_f64, f64::max);
    let (mut volume, mut error, mut scale) = (0.0, 0.0, 0.0);
    for &(face, side) in parts {
        let rec = t.faces.get(face)?;
        let flux = face_flux(t, rec, c, level);
        let Some(flux) = flux else {
            return Some(Measured {
                volume: f64::NAN,
                error: f64::INFINITY,
                verdict: Verdict::Unknown,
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
    let flat = FLAT * reach * reach * reach;
    let verdict = decide(volume, error, scale, flat);
    Some(Measured {
        volume,
        error,
        verdict,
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
fn face_flux(t: &Tables, face: &FaceRecord, c: Vec3, level: Level) -> Option<Estimate> {
    let est = match &face.surface {
        Surface::Plane(_) => plane_flux(t, face, c, level)?,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            revolved_flux(face, face.surface.turned()?, c, level)?
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => {
            let (lo, hi) = (
                curved_flux(face, c, Rule(level.rules[0]), level)?,
                curved_flux(face, c, Rule(level.rules[1]), level)?,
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
fn plane_flux(t: &Tables, face: &FaceRecord, c: Vec3, level: Level) -> Option<Estimate> {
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
            area += sign * use_area(curve, lo, hi, at, n, level, &mut error)?;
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
fn use_area(
    curve: &Curve,
    lo: f64,
    hi: f64,
    at: Point3,
    n: Vec3,
    level: Level,
    error: &mut f64,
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
    let sweep = |rule: Rule| {
        edge_panels(curve, lo, hi, level)
            .into_iter()
            .try_fold(0.0, |acc, (a, b)| {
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
fn edge_panels(curve: &Curve, lo: f64, hi: f64, level: Level) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = Vec::new();
    if let Curve::Nurbs(n) = curve
        && n.degree() < 2
    {
        cuts.extend(n.knots().iter().copied().filter(|&k| k > lo && k < hi));
        cuts.dedup();
    }
    let mut out = Vec::new();
    let mut ends = vec![lo];
    ends.extend(cuts);
    ends.push(hi);
    for w in ends.windows(2) {
        if let [x, y] = *w {
            out.extend(cut(x, y, &[], level.curve_parts));
        }
    }
    out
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

/// The net of a NURBS surface or a procedural one.
fn net_of(surface: &Surface) -> Option<&scx_nurbs_surface::NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => Some(p.net()),
        _ => None,
    }
}

impl<'a> Net<'a> {
    fn new(surface: &'a Surface) -> Self {
        let mut corners: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        let mut knots: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        if let Some(net) = net_of(surface) {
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
        Self {
            surface,
            corners,
            knots,
        }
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
fn panels(
    curve: &Curve2,
    lo: f64,
    hi: f64,
    net: Option<&Net<'_>>,
    level: Level,
) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = Vec::new();
    // A curve of degree 2 or more is smooth enough between its knots (and its sampled
    // pieces are checked by their two rules); a polyline's corners are cut.
    if let Curve2::Nurbs(n) = curve
        && n.degree() < 2
    {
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
                let (p, q) = (curve.point(x), curve.point(y));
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
                out.extend(cut_again(cut(x, y, &at, parts), &knots));
            }
            (Curve2::Line(_), None) => out.push((x, y)),
            _ => {
                let at = knots_on(curve, x, y);
                // The level's pieces spread over the stretches between knots, one at least
                // in each.
                let parts = level.curve_parts.div_ceil(at.len() + 1);
                out.extend(cut(x, y, &at, parts));
            }
        }
    }
    out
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

/// The integral of `h` over a cylinder, cone, sphere or torus face's uv domain, in closed
/// form ([`Turned`]): the closed integral over its loops of `P dphi`, exact on a
/// meridian line and zero on a parallel; any other pcurve by the level's two rules (its
/// error their difference).
fn revolved_flux(face: &FaceRecord, rev: Turned, c: Vec3, level: Level) -> Option<Estimate> {
    let c = Point3::new(c.x, c.y, c.z);
    let net = Net::new(&face.surface);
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
        let theta0 = rev.theta(lp.uses.first().map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => curve.point(interval.min()).x,
            UseGeom::Point(p) => p.x,
        })?);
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
                let (p, q) = (curve.point(lo), curve.point(hi));
                if p.y == q.y {
                    continue;
                }
                if p.x == q.x {
                    let theta = rev.theta(p.x);
                    let (pa, pb) = (rev.phi(p.y).0, rev.phi(q.y).0);
                    value += sign * rev.meridian(c, theta0, theta, pa, pb);
                    continue;
                }
            }
            let sweep = |rule: Rule| {
                panels(curve, lo, hi, Some(&net), level)
                    .into_iter()
                    .try_fold(0.0, |acc, (a, z)| {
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

/// The integral of `h` over the face's uv domain, by Green's theorem and `rule`.
fn curved_flux(face: &FaceRecord, c: Vec3, rule: Rule, level: Level) -> Option<f64> {
    let surface = &face.surface;
    let net = Net::new(surface);
    // Every inner integral runs along `u` at one `v`: the basis or the profile at that `v` is
    // read once for all its nodes.
    let mut jets = surface.jets::<1>();
    let mut total = 0.0;
    for lp in &face.loops {
        // Any one `u` serves as the reference of a loop: the constant drops from a closed
        // integral of `dv`.
        let uref = lp.uses.first().map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => curve.point(interval.min()).x,
            UseGeom::Point(p) => p.x,
        })?;
        for u in &lp.uses {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let sign = match u.sense {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let mut piece = 0.0;
            for (a, z) in panels(curve, interval.min(), interval.max(), Some(&net), level) {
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

#[cfg(test)]
mod tests {
    use super::*;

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
            let (lo, hi) = range.unwrap();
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
        let net = Net::new(&rec.surface);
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
            assert!(!Net::new(&surface).has_more_knots());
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
