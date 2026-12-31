// Written for solidcorex. Apache-2.0.
//! A point inside a face (the pin's `CalculateAnInternalPoint`, `face::p2::internal_point`):
//! the one scan the Boolean classifies its faces by and a caller asks for a face's
//! interior point with.
//!
//! | pin (`topology::face::p2`) | here |
//! |---|---|
//! | 20 constant-v then 20 constant-u lines over the face's uv domain, at `j / 21` | the scan lines of [`SCANS`] over the box of the loops, along then across |
//! | each line classified against the face (`sm_FaceClassifyUVLine`), the first interval inside the face | each line cut by the loops' samples, its runs widest first, the first whose middle the face's own test proves inside ([`FaceRecord::contains_uv`]) |
//! | the point at `0.45` of that interval | the run's middle |
//! | a face no line meets inside: `NoInteriorPoint` | `None`, after the loops are sampled finer ([`DENSITIES`]) |
//!
//! Any point the face's own test proves inside is a point of the face, so the two routes
//! answer the same question; the point itself may differ.

use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::boundary::UvSide;
use crate::record::{EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::view::{Face, Stage};

/// Samples per use when a loop is measured in uv.
const SAMPLES: usize = 16;

/// The scan lines' fractions of the box, in order: off the middle by an odd step, so a
/// line seldom runs through a vertex.
const SCANS: [f64; 5] = [0.513_791, 0.381_966, 0.618_034, 0.257_135, 0.742_865];

/// [`SCANS`] and then lines nearer the box's sides, for [`FaceRecord::inner_uvs`]: a wall
/// that thins from one side of the face to the other is thickest near a side (CO7).
const SCANS_ACROSS: [f64; 9] = [
    0.513_791, 0.381_966, 0.618_034, 0.257_135, 0.742_865, 0.097_014, 0.902_986, 0.031_623,
    0.968_377,
];

/// The pin's interior line samples (`face::p2::interior_line_samples`, the lines of
/// `CalculateAnInternalPoint`): 20 lines at `j / 21` of the box, `j = 0..20`, along then
/// across, for [`FaceRecord::line_uvs`].
const LINES: [f64; 20] = [
    0.0 / 21.0,
    1.0 / 21.0,
    2.0 / 21.0,
    3.0 / 21.0,
    4.0 / 21.0,
    5.0 / 21.0,
    6.0 / 21.0,
    7.0 / 21.0,
    8.0 / 21.0,
    9.0 / 21.0,
    10.0 / 21.0,
    11.0 / 21.0,
    12.0 / 21.0,
    13.0 / 21.0,
    14.0 / 21.0,
    15.0 / 21.0,
    16.0 / 21.0,
    17.0 / 21.0,
    18.0 / 21.0,
    19.0 / 21.0,
];

/// The samples per use [`FaceRecord::inner_uv`] tries, in order: a region narrower than its
/// loops' chords' sag at the first (a ring 0.01 wide between circles of radius 4, whose
/// 16-chord polygons cross) is found at a finer one (research 75, BO29). Each finer try runs
/// only when the coarser found no point, and reads where the loops cross a scan line on their
/// curves, not on their chords ([`crossing`]): the sag of 4096 chords of a circle of radius
/// 12200 is 3.6e-3, and a ring 2e-5 wide there is a face (PF7887, the pin's #36984).
const DENSITIES: [usize; 3] = [SAMPLES, 16 * SAMPLES, 256 * SAMPLES];

impl FaceRecord {
    /// A uv point inside the region the record's loops bound: the middle of the widest run
    /// of a scan line across its loops' samples that [`FaceRecord::contains_uv`] proves
    /// inside, at the first of the sampling densities that finds one. `None` when no scan
    /// line finds such a run (a region the test cannot prove, a sliver the scans miss).
    #[must_use]
    pub fn inner_uv(&self) -> Option<Point2> {
        DENSITIES.into_iter().find_map(|n| self.inner_uv_at(n))
    }

    /// [`FaceRecord::inner_uv`] at one of the sampling densities.
    fn inner_uv_at(&self, samples: usize) -> Option<Point2> {
        let mut got = None;
        scan_each(self, samples, &SCANS, |uv| {
            got = Some(uv);
            true
        });
        got
    }

    /// [`FaceRecord::inner_uv`] for a caller that pays for it or may stop it: `charge` is told
    /// before each sampling density what it comes to, one unit for each [`SAMPLES`] samples of
    /// the loops' uses. The answer is the same.
    ///
    /// The boundary the points are proved against is not told: a caller with a budget or a stop
    /// calls [`Face::read_region_within`] before.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the look.
    pub fn inner_uv_by<E>(
        &self,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Point2>, E> {
        let uses: usize = self.loops.iter().map(|l| l.uses.len()).sum();
        for n in DENSITIES {
            charge((uses * (n / SAMPLES)) as u64)?;
            if let Some(uv) = self.inner_uv_at(n) {
                return Ok(Some(uv));
            }
        }
        Ok(None)
    }

    /// Points inside the record's region, one for each scan line that finds one, along then
    /// across, with lines nearer the box's sides after the middle ones, at the first sampling
    /// density that finds any: the first is [`FaceRecord::inner_uv`]'s point.
    #[must_use]
    pub fn inner_uvs(&self) -> Vec<Point2> {
        DENSITIES
            .into_iter()
            .map(|n| self.inner_uvs_at(n))
            .find(|uvs| !uvs.is_empty())
            .unwrap_or_default()
    }

    /// [`FaceRecord::inner_uvs`] at one of the sampling densities.
    fn inner_uvs_at(&self, samples: usize) -> Vec<Point2> {
        let mut uvs = Vec::new();
        scan_each(self, samples, &SCANS_ACROSS, |uv| {
            uvs.push(uv);
            false
        });
        uvs
    }

    /// [`FaceRecord::inner_uvs`] for a caller that pays for it or may stop it, as
    /// [`FaceRecord::inner_uv_by`] is for the first of the points: `charge` is told before each
    /// sampling density one unit for each [`SAMPLES`] samples of the loops' uses and each scan
    /// line they are held against. The answer is the same.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the look.
    pub fn inner_uvs_by<E>(
        &self,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Vec<Point2>, E> {
        let uses: usize = self.loops.iter().map(|l| l.uses.len()).sum();
        for n in DENSITIES {
            charge((uses * (n / SAMPLES) * 2 * SCANS_ACROSS.len()) as u64)?;
            let uvs = self.inner_uvs_at(n);
            if !uvs.is_empty() {
                return Ok(uvs);
            }
        }
        Ok(Vec::new())
    }
}

impl FaceRecord {
    /// Points inside the record's region, the middle of every run of each of [`LINES`] (along,
    /// then across) that [`FaceRecord::contains_uv`] proves inside, in order along each line,
    /// at the first sampling density that finds any (the pin's `interior_line_samples` at
    /// `0.5`, which the pin's room test samples a planar face's trim by,
    /// `wall_room::sample_planar_trim`). A narrow region the uv grid of a caller misses, as a
    /// frame thinner than the grid's spacing, has a run on most lines.
    #[must_use]
    pub fn line_uvs(&self) -> Vec<Point2> {
        DENSITIES
            .into_iter()
            .map(|n| {
                let mut uvs = Vec::new();
                scan_runs(self, n, &LINES, Runs::Every, |uv| {
                    uvs.push(uv);
                    false
                });
                uvs
            })
            .find(|uvs| !uvs.is_empty())
            .unwrap_or_default()
    }
}

impl<S: Stage> Face<'_, S> {
    /// A uv point inside the face: [`FaceRecord::inner_uv`].
    #[must_use]
    pub fn inner_uv(self) -> Option<Point2> {
        self.rec.inner_uv()
    }

    /// A point of the face away from its boundary (the pin's `CalculateAnInternalPoint`):
    /// its surface at [`Face::inner_uv`]. `None` where that is.
    #[must_use]
    pub fn inner_point(self) -> Option<Point3> {
        self.rec.inner_uv().map(|uv| self.rec.surface.point(uv))
    }

    /// [`Face::inner_point`], paid as [`FaceRecord::inner_uv_by`] is.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the look.
    pub fn inner_point_by<E>(
        self,
        charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Point3>, E> {
        let uv = self.rec.inner_uv_by(charge)?;
        Ok(uv.map(|uv| self.rec.surface.point(uv)))
    }
}

/// Where the piece of `u`'s image between its samples `k` and `k + 1` of `samples` crosses the
/// scan line at `at`, across it: halved on the curve down to neighbouring parameters. `None`
/// where the piece does not cross it (a use's end off the next one's start).
fn crossing(u: &EdgeUse, samples: usize, k: usize, across: bool, at: f64) -> Option<f64> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let end = |k: usize| parameter(interval, u.sense, k as f64 / samples as f64);
    let read = |t: f64| {
        let p = curve.point(t);
        if across { (p.x, p.y) } else { (p.y, p.x) }
    };
    let (mut a, mut b) = (end(k), end(k + 1));
    let above = read(a).0 > at;
    if (read(b).0 > at) == above {
        return None;
    }
    loop {
        let t = 0.5 * (a + b);
        if t == a || t == b {
            return Some(read(t).1);
        }
        if (read(t).0 > at) == above {
            a = t;
        } else {
            b = t;
        }
    }
}

/// The parameter at the fraction `f` of a use, in its own direction.
fn parameter(interval: &Extent1d, sense: Sense, f: f64) -> f64 {
    match sense {
        Sense::Forward => interval.min() + f * interval.length(),
        Sense::Reversed => interval.max() - f * interval.length(),
    }
}

/// A loop's `samples` per use in uv, in its own direction.
fn ring_of(lp: &LoopRecord, samples: usize) -> Vec<Point2> {
    let mut out = Vec::with_capacity(lp.uses.len() * samples);
    for u in &lp.uses {
        match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                for k in 0..samples {
                    let f = k as f64 / samples as f64;
                    out.push(curve.point(parameter(interval, u.sense, f)));
                }
            }
            UseGeom::Point(p) => out.push(*p),
        }
    }
    out
}

/// The use whose image gave the sample `i` of [`ring_of`], and which of its samples it is.
fn use_at(lp: &LoopRecord, samples: usize, mut i: usize) -> Option<(&EdgeUse, usize)> {
    for u in &lp.uses {
        let n = match &u.geom {
            UseGeom::Pcurve { .. } => samples,
            UseGeom::Point(_) => 1,
        };
        if i < n {
            return Some((u, i));
        }
        i -= n;
    }
    None
}

/// Gives `take` points inside `face`'s region with its loops sampled `samples` times per
/// use, until it returns true: on each line of `scans` (along, then across), the middle of
/// the widest run the face's own test proves inside.
fn scan_each(face: &FaceRecord, samples: usize, scans: &[f64], take: impl FnMut(Point2) -> bool) {
    scan_runs(face, samples, scans, Runs::Widest, take);
}

/// Which runs of a scan line [`scan_runs`] gives.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Runs {
    /// The widest one the face's test proves inside.
    Widest,
    /// Every one it proves inside, in order along the line.
    Every,
}

/// [`scan_each`], giving the middle of the runs `runs` names on each line.
fn scan_runs(
    face: &FaceRecord,
    samples: usize,
    scans: &[f64],
    runs: Runs,
    mut take: impl FnMut(Point2) -> bool,
) {
    let rings: Vec<Vec<Point2>> = face.loops.iter().map(|lp| ring_of(lp, samples)).collect();
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in rings.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    if !(lo.x <= hi.x && lo.y <= hi.y) {
        return;
    }
    for across in [false, true] {
        for &f in scans {
            let mut hits = Vec::new();
            let at = if across {
                lo.x + f * (hi.x - lo.x)
            } else {
                lo.y + f * (hi.y - lo.y)
            };
            for (lp, r) in face.loops.iter().zip(&rings) {
                let n = r.len();
                for i in 0..n {
                    let (Some(a), Some(b)) = (r.get(i), r.get((i + 1) % n)) else {
                        continue;
                    };
                    let (a0, a1, b0, b1) = if across {
                        (a.x, a.y, b.x, b.y)
                    } else {
                        (a.y, a.x, b.y, b.x)
                    };
                    if (a0 > at) != (b0 > at) {
                        // perf: about 50 points of the curve for each crossing, in a finer try.
                        let exact = (samples > SAMPLES)
                            .then(|| use_at(lp, samples, i))
                            .flatten()
                            .and_then(|(u, k)| crossing(u, samples, k, across, at));
                        let chord = || a1 + (at - a0) / (b0 - a0) * (b1 - a1);
                        hits.push(exact.unwrap_or_else(chord));
                    }
                }
            }
            hits.sort_by(f64::total_cmp);
            let mut order: Vec<(f64, f64)> = hits
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&[s, e]| (s, e))
                .collect();
            if runs == Runs::Widest {
                order.sort_by(|p, q| (q.1 - q.0).total_cmp(&(p.1 - p.0)));
            }
            for (s, e) in order {
                let mid = 0.5 * (s + e);
                let uv = if across {
                    Point2::new(at, mid)
                } else {
                    Point2::new(mid, at)
                };
                if face.contains_uv(uv) == Some(UvSide::Inside) {
                    if take(uv) {
                        return;
                    }
                    if runs == Runs::Widest {
                        break;
                    }
                }
            }
        }
    }
}
