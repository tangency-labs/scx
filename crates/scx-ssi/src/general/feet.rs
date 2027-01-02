// Written for solidcorex. Apache-2.0.
//! How far the field side of a touch bends along the chords of the net side.
//!
//! A touch line is cut into chords of the net side's uv ([`super::valley`]). The curve and its two
//! pcurves share one parameter, so over a chord each side runs along a straight uv step of its own,
//! and leaves the curve by an eighth of its second derivative along that step. A side whose
//! parameter runs unevenly along the line bends much there though the line is straight and the
//! other side's chords lie on it.
//!
//! The field side's step is not read from feet: it is taken from both sides' partials over
//! boxes that hold the contact ([`steps`]), so the chords are placed before any is measured.
//! For a chord whose ends lie on both sides exactly, in a chart regular over its box, that bounds
//! the step and so the bend. For feet that are only near, or where the equations have no proved
//! solution, the count is an estimate. Either way it only spaces the chords: a branch's certificate
//! reads the field side's own steps, distance and box over each chord again.
//! One box over a whole line pairs the slowest place of an uneven side with its fastest, so the
//! line is cut into stretches while that asks for fewer chords ([`Feet::stretches`]). Every box
//! read is paid for before it is made, by the parts it reads ([`Meter`], [`size`]); over a box of
//! more than [`MOST`] the bend is not looked for, and is taken as where none is proved.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::field::{jet_bounds, quarters};
use super::net::up;
use super::pieces::boxes_apart;
use super::zeros::{lerp, path_bend};
use crate::error::SsiError;

/// A caller's balance and stop, for work that a square's own unit does not cover.
pub(super) struct Meter<'b> {
    pub(super) budget: &'b mut Budget,
    pub(super) stop: &'b Stop,
}

impl Meter<'_> {
    /// Pays for `work` parts read or stations before they are, and reads the stop.
    pub(super) fn pay(&mut self, work: usize) -> Result<(), SsiError> {
        self.budget
            .charge(u64::try_from(work).unwrap_or(u64::MAX))?;
        self.stop.check()?;
        Ok(())
    }

    /// Pays for one read of `s` over `at` by its [`size`]. `false`, for one unit, where it has none:
    /// the read is not to be made.
    pub(super) fn pay_read(&mut self, s: &Surface, at: Extent2d) -> Result<bool, SsiError> {
        let units = size(s, at);
        self.pay(units.unwrap_or(1))?;
        Ok(units.is_some())
    }
}

/// The most units one box read may take ([`size`]).
const MOST: usize = 256;

/// The poles read for one unit: a bicubic part's.
const POLES: usize = 16;

/// The units one read of `s` over `at` takes, a box or partials: the parts it is cut into at the knot
/// lines, each copy of a period counted ([`Surface::jet_parts`]), by the poles of each. `None` for
/// more than [`MOST`], told by a search of the knots no longer than that. The box of a net's
/// control points reads no more poles than its parts have.
fn size(s: &Surface, at: Extent2d) -> Option<usize> {
    let each = match s {
        Surface::Nurbs(n) => {
            let order = |axis| n.knot_vector(axis).degree() + 1;
            (order(ParamAxis::U) * order(ParamAxis::V)).div_ceil(POLES)
        }
        _ => 1,
    };
    Some(s.jet_parts(at, MOST / each)? * each)
}

/// A surface as its NURBS form over an extent, in its own uv.
pub(super) type AsNet = (Surface, Arc<NurbsSurface<3>>);

/// `s` over `e` as its NURBS form.
pub(super) fn as_net(s: &Surface, e: &Extent2d) -> Option<AsNet> {
    let n = match s {
        Surface::Nurbs(n) => Arc::clone(n),
        _ => Arc::new(s.to_nurbs(e).ok()?),
    };
    Some((Surface::Nurbs(Arc::clone(&n)), n))
}

/// How many times a stretch is cut in four at most ([`Feet::stretches`]).
const CUTS: u32 = 6;

/// How many of them where no bound is proved over it.
const BLIND_CUTS: u32 = 2;

/// A stretch of at most this many chords is not cut.
const FEW: usize = 8;

/// How many times [`steps`] quarters its box at most.
const DEPTH: u32 = 3;

/// How many times [`trimmed`] goes round its box at most.
const TRIMS: usize = 24;

/// A part of a touch line, from `from` up to `to`, with the chords of equal steps that keep the field side's
/// sag in it within half the bar.
pub(super) struct Stretch {
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) chords: usize,
    /// `|S_dd|` of the field side for a net side's uv step there, in the form of
    /// [`super::field::along`]: bounds where they are proved (module docs), else a guess of its size.
    pub(super) bends: [f64; 3],
}

/// The two sides of a piece's touches: the net side, and the field side over a box of its uv that
/// holds the piece's contacts.
#[derive(Clone)]
pub(super) struct Feet<'a> {
    net: Option<Surface>,
    /// The net side's piece.
    uv: Extent2d,
    field: Option<&'a AsNet>,
    over: Extent2d,
    tol: f64,
}

/// A line in the net side's uv: whether it runs along `u`, the range across that holds it, the
/// bar, and the bend taken where none is proved.
struct Line {
    along_u: bool,
    across: [f64; 2],
    bar: f64,
    blind: f64,
}

/// One part of a [`Line`]: its range in uv, its chords' count, the bends that ask for it, the
/// field side's box, and whether the bends are proved.
struct Part {
    range: [f64; 2],
    chords: usize,
    bends: [f64; 3],
    over: Extent2d,
    proved: bool,
}

impl<'a> Feet<'a> {
    /// For the net side's piece `ns` over `uv`.
    pub(super) fn new(
        (ns, uv): (&Surface, Extent2d),
        field: Option<&'a AsNet>,
        over: Extent2d,
        tol: f64,
    ) -> Self {
        Self {
            net: as_net(ns, &uv).map(|n| n.0),
            uv,
            field,
            over,
            tol,
        }
    }

    /// `span` of a line, in the units `along` is `[0, 1]` in, in stretches from its start to its
    /// end. A stretch is cut in four where that asks for a fifth fewer chords. Where no bound is
    /// proved, `blind` (the net side's largest second partial) is taken for the bend in every
    /// direction.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`], the caller's: never taken for a bend that
    /// is not known.
    pub(super) fn stretches(
        &self,
        along_u: bool,
        (along, across): ([f64; 2], [f64; 2]),
        span: [f64; 2],
        bar: f64,
        blind: f64,
        work: &mut Meter<'_>,
    ) -> Result<Vec<Stretch>, SsiError> {
        let line = Line {
            along_u,
            across,
            bar,
            blind,
        };
        let at = |u: f64| {
            if u >= 1.0 {
                along[1]
            } else {
                lerp(along[0], along[1], u)
            }
        };
        let mut parts = Vec::new();
        let whole = self.part(&line, span.map(at), self.over, work)?;
        self.cut(&line, whole, CUTS, &mut parts, work)?;
        let count = parts.len();
        let back = |x: f64| ((x - along[0]) / (along[1] - along[0])).clamp(span[0], span[1]);
        Ok(parts
            .into_iter()
            .enumerate()
            .map(|(i, p)| Stretch {
                from: back(p.range[0]),
                to: if i + 1 == count {
                    span[1]
                } else {
                    back(p.range[1])
                },
                chords: p.chords,
                bends: p.bends,
            })
            .collect())
    }

    fn cut(
        &self,
        line: &Line,
        whole: Part,
        depth: u32,
        out: &mut Vec<Part>,
        work: &mut Meter<'_>,
    ) -> Result<(), SsiError> {
        let depth = if whole.proved {
            depth
        } else {
            depth.min(BLIND_CUTS)
        };
        if whole.chords > FEW && depth > 0 {
            let [lo, hi] = whole.range;
            let at =
                [0.0, 0.25, 0.5, 0.75, 1.0].map(|s| if s == 1.0 { hi } else { lerp(lo, hi, s) });
            let mut parts = Vec::with_capacity(4);
            for w in at.windows(2) {
                if let [a, b] = w {
                    parts.push(self.part(line, [*a, *b], whole.over, work)?);
                }
            }
            let sum = parts
                .iter()
                .fold(0_usize, |s, p| s.saturating_add(p.chords));
            // A part with a bound where the whole has none is worth its cut.
            let worth = sum < whole.chords - whole.chords / 5
                || (!whole.proved && parts.iter().any(|p| p.proved));
            if worth && at.is_sorted_by(|a, b| a < b) {
                for p in parts {
                    self.cut(line, p, depth - 1, out, work)?;
                }
                return Ok(());
            }
        }
        out.push(whole);
        Ok(())
    }

    fn part(
        &self,
        line: &Line,
        range: [f64; 2],
        over: Extent2d,
        work: &mut Meter<'_>,
    ) -> Result<Part, SsiError> {
        let [p, q] = range;
        // The stretches' ends are rounded: a little past them is held too, within the piece (past
        // the net side's own rim nothing is bounded).
        let pad = 1e-9 * (q - p);
        let [lo, hi] = if line.along_u {
            [self.uv.x_min(), self.uv.x_max()]
        } else {
            [self.uv.y_min(), self.uv.y_max()]
        };
        let (p, q) = ((p - pad).max(lo), (q + pad).min(hi));
        let [c, d] = line.across;
        let of = |over, bends: [f64; 3], proved| {
            let on = if line.along_u { bends[0] } else { bends[2] };
            Part {
                range,
                chords: count(on, q - p, line.bar),
                bends,
                over,
                proved,
            }
        };
        let blind = of(over, [line.blind; 3], false);
        let (Some(net), Some(field)) = (&self.net, self.field) else {
            return Ok(blind);
        };
        let part = if line.along_u {
            Extent2d::from_bounds(p, c, q, d)
        } else {
            Extent2d::from_bounds(c, p, d, q)
        };
        let Some(part) = part else {
            return Ok(blind);
        };
        // A box over many knot spans (the field side's pieces near a piece may lie far apart) is not
        // read: the parts of this line's cuts have the same box to start from.
        if size(net, part).is_none() || size(&field.0, over).is_none() {
            work.pay(1)?;
            return Ok(blind);
        }
        let Some(over) = trimmed((net, part), (&field.0, over), self.tol, work)? else {
            // No contact over it.
            return Ok(of(over, [0.0; 3], true));
        };
        Ok(match bends((net, part), field, over, work)? {
            Some(b) => of(over, b, true),
            None => Part { over, ..blind },
        })
    }
}

/// The chords of equal steps over `len` that keep the sag of the second derivative `bend` within
/// half of `bar`.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "a count past the range saturates, and is refused as too many"
)]
fn count(bend: f64, len: f64, bar: f64) -> usize {
    let k = (Ivl::from(bend) * Ivl::from(len) * Ivl::from(len) / (Ivl::from(4.0) * Ivl::from(bar)))
        .hi
        .max(0.0)
        .sqrt();
    (up(k).ceil() as usize).max(1)
}

/// The part of `over` on the field side `fs` that may touch the net side over `at`: its quarters at
/// each end are taken off while their boxes are apart from the net side's. `None` where nothing
/// is left.
fn trimmed(
    (ns, at): (&Surface, Extent2d),
    (fs, over): (&Surface, Extent2d),
    tol: f64,
    work: &mut Meter<'_>,
) -> Result<Option<Extent2d>, SsiError> {
    if !work.pay_read(ns, at)? {
        return Ok(Some(over));
    }
    let Some(target) = ns.box_over(at) else {
        return Ok(Some(over));
    };
    let mut apart = |q: Extent2d| -> Result<bool, SsiError> {
        Ok(work.pay_read(fs, q)?
            && fs
                .box_over(q)
                .is_some_and(|b| boxes_apart(&b, &target, tol)))
    };
    if apart(over)? {
        return Ok(None);
    }
    let mut over = over;
    for _ in 0..TRIMS {
        let before = over;
        for side in 0..4 {
            let (x0, x1, y0, y1) = (over.x_min(), over.x_max(), over.y_min(), over.y_max());
            let (x, y) = (0.25 * (x1 - x0), 0.25 * (y1 - y0));
            let (off, kept) = match side {
                0 => ([x0, y0, x0 + x, y1], [x0 + x, y0, x1, y1]),
                1 => ([x1 - x, y0, x1, y1], [x0, y0, x1 - x, y1]),
                2 => ([x0, y0, x1, y0 + y], [x0, y0 + y, x1, y1]),
                _ => ([x0, y1 - y, x1, y1], [x0, y0, x1, y1 - y]),
            };
            let part =
                |[a, b, c, d]: [f64; 4]| Extent2d::hull([Point2::new(a, b), Point2::new(c, d)]);
            if let (Some(off), Some(kept)) = (part(off), part(kept))
                && apart(off)?
            {
                over = kept;
            }
        }
        if over == before {
            break;
        }
    }
    Ok(Some(over))
}

/// Bounds of the second derivative of the field side along the uv chord there that goes with a uv
/// step of the net side `ns`, for a contact of the two over `at` and `over`. The vertices' own
/// distance from the field side is not counted: a branch's certificate counts it.
///
/// `None` where the steps or the partials have no bound.
fn bends(
    net: (&Surface, Extent2d),
    (fs, n): &AsNet,
    over: Extent2d,
    work: &mut Meter<'_>,
) -> Result<Option<[f64; 3]>, SsiError> {
    let Some(d) = steps(net, (fs, n, over), DEPTH, work)? else {
        return Ok(None);
    };
    let at = [
        Ivl::new(over.x_min(), over.x_max()),
        Ivl::new(over.y_min(), over.y_max()),
    ];
    let [du, dv] = d;
    let mut bend = |d| -> Result<Option<f64>, SsiError> {
        let read = work.pay_read(fs, over)?;
        Ok(read
            .then(|| path_bend(n, at, d, [Ivl::from(0.0); 2]))
            .flatten())
    };
    let (Some(along_u), Some(along_v)) = (bend(du)?, bend(dv)?) else {
        return Ok(None);
    };
    // The two steps' mixed term, by the bounds of the partials.
    if !work.pay_read(fs, over)? {
        return Ok(None);
    }
    let Some((_, k)) = jet_bounds(n, Some(over)) else {
        return Ok(None);
    };
    let ([a, b], [c, d]) = (du.map(Ivl::mag), dv.map(Ivl::mag));
    let mixed = up(k[0] * a * c + k[1] * (a * d + b * c) + k[2] * b * d);
    let out = [along_u, mixed, along_v];
    Ok(out.iter().all(|x| x.is_finite()).then_some(out))
}

/// The field side's uv velocity along a contact for the net side's `(1, 0)` and for its `(0, 1)`,
/// at every point of the contact over `at` and `over` ([`bends`]): a chord's step is the mean
/// of the velocities along it, so it lies in their hull.
///
/// At a point `S_s ds + S_t dt` is the net side's partial. Two linear maps of that, normal to
/// `S_t` and to `S_s` at the box's middle, are two equations for `(ds, dt)`, with the maps'
/// values enclosed over the box. A box they are not proved independent over is quartered.
fn steps(
    (ns, at): (&Surface, Extent2d),
    (fs, n, over): (&Surface, &NurbsSurface<3>, Extent2d),
    depth: u32,
    work: &mut Meter<'_>,
) -> Result<Option<[[Ivl; 2]; 2]>, SsiError> {
    if work.pay_read(ns, at)?
        && work.pay_read(fs, over)?
        && let Some(d) = solved((ns, at), (fs, n, over))
    {
        return Ok(Some(d));
    }
    let (Some(depth), Some(parts)) = (depth.checked_sub(1), quarters(&over)) else {
        return Ok(None);
    };
    let hull = |[x, y]: [Ivl; 2], [z, w]: [Ivl; 2]| [x.hull(z), y.hull(w)];
    let mut all: Option<[[Ivl; 2]; 2]> = None;
    for q in parts {
        let Some([c, d]) = steps((ns, at), (fs, n, q), depth, work)? else {
            return Ok(None);
        };
        all = Some(all.map_or([c, d], |[a, b]| [hull(a, c), hull(b, d)]));
    }
    Ok(all)
}

/// [`steps`] from the one box `over`; `None` where the maps are not proved independent over it.
fn solved(
    (ns, at): (&Surface, Extent2d),
    (fs, n, over): (&Surface, &NurbsSurface<3>, Extent2d),
) -> Option<[[Ivl; 2]; 2]> {
    let mid = over.mid();
    let jet = n.jet::<1>([mid.x, mid.y], [Approach::Above; 2]).ok()?;
    let (s, t) = (Vec3::from(jet.get(1, 0)?), Vec3::from(jet.get(0, 1)?));
    let across = |a: Vec3, b: Vec3| (a - b * (a.dot(b) / b.dot(b))).to_array();
    let maps = [across(s, t), across(t, s), [0.0; 3]];
    let (m, f) = (
        ns.jet_over_mapped(at, &maps)?,
        fs.jet_over_mapped(over, &maps)?,
    );
    let det = f.su.x * f.sv.y - f.sv.x * f.su.y;
    if !det.is_positive() {
        return None;
    }
    let step = |p: Vec3<Ivl>| {
        [
            (p.x * f.sv.y - f.sv.x * p.y) / det,
            (f.su.x * p.y - p.x * f.su.y) / det,
        ]
    };
    Some([step(m.su), step(m.sv)])
}
