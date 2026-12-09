// Written for solidcorex. Apache-2.0.
//! Which spans are drawn ([`Cover`], research 88 PF2497): the pin's `cover` and
//! `split_folded` (`hlr.rs`, #27342), on the spans' exact images.
//!
//! Two drawn images that lie on each other are one line on the sheet; drawn twice, a hidden
//! line's dashes fill each other's gaps and read as a solid line. So a span whose every
//! point lies within the drawing's coincidence of spans that draw that place is not drawn.
//!
//! - **The coincidence** is the scene's finest zone (`pad`): the distance within which two
//!   images' crossings are one meet ([`super::groups`], [`super::coincide`]). Two images
//!   that close are one place to the cuts already; they are one place to the drawing too.
//!   The pin checks points every 1e-4 of the scene against `1e-7 + 1e-9 scale` plus the
//!   chords' sag; here the test is closed form, not sampled.
//! - **The test** is on the images themselves: a straight piece by its points' distance
//!   from the coverers' segments ([`super::covered`], exact for segments); a conic arc as its
//!   chords, each with the proved distance from it to the arc, taken from the coverers'
//!   reach ([`super::sub_chords`]) and added to the covered span's own. A curve drawn as
//!   chords carries its sag the same way. A rounding margin of the points computed is
//!   added; no other allowance.
//! - **Whole spans only**, as the pin's whole pieces: a span partly covered is drawn. A
//!   coincident run that starts inside a span therefore leaves it drawn twice where they
//!   overlap, as in the pin; cutting there is row PF2499.
//! - **The fold** ([`Work::fold_cuts`], the pin's `split_folded`): a circle or ellipse seen
//!   edge-on is a segment its image covers twice, out and back. Its hidden spans are cut
//!   where the image turns and where the other pass has a hidden end, so the way back is
//!   whole spans lying on the way out, which cover them.

use scx_num::budget::Exhausted;
use scx_num::vector2d::Point2;
use scx_planar::Curve2;

use super::{Cover, Open, Visibility, Work, conic_part, covered, sub_chords};
use crate::error::HlrError;
use crate::project::{Map, meet};
use crate::tolerance::ROUNDING;

/// A part of a span's image: the image and how far the curve may lie from it.
type Part = (Curve2, f64);

/// A band a coverer draws: a segment and the distance within which a point is on it.
type Band = (Point2, Point2, f64);

/// The deepest a covered span's conic arc is halved into chords before it is left drawn.
const ARC_DEPTH: u32 = 24;

/// How many spans are covered between two stop checks.
const POLL: usize = 256;

impl Work<'_, '_> {
    /// The drawing's coincidence: the scene's finest zone, within which two images'
    /// crossings are one meet (the cuts' `pad`), and so two images one place on the sheet.
    fn sheet_pad(&self) -> f64 {
        self.res.zone().mm()
    }

    /// The rounding of a point of an image computed here (a part's ends, its control
    /// points): a few roundings of the scene's coordinates.
    fn image_rounding(&self) -> f64 {
        16.0 * ROUNDING * self.reach.max(1.0)
    }

    /// `spans` with the hidden spans of every circle or ellipse seen edge-on cut where its
    /// image turns and at the other pass's place of each hidden end (the pin's
    /// `split_folded`). A cut that would leave a part whose image is within the coincidence
    /// of a point is not made. Other spans are as they were.
    pub(super) fn fold_cuts(&self, spans: Vec<Open>) -> Vec<Open> {
        use core::f64::consts::{PI, TAU};
        let pad = self.sheet_pad();
        let mut marks: Vec<Option<Vec<(f64, f64)>>> = vec![None; self.items.len()];
        // The turns are at `base + k pi`, and `t` and `2 base - t` are one place on the
        // screen (the image runs as `cos(t - base)`).
        for (n, item) in self.items.iter().enumerate() {
            let mut bases = item.pieces.iter().map(|p| match p.map {
                Map::EdgeOn { base, .. } => Some(base),
                _ => None,
            });
            let Some(Some(base)) = bases.next() else {
                continue;
            };
            if bases.any(|b| b.is_none()) || item.curve.is_none() {
                continue;
            }
            let mut m = vec![(base, PI)];
            for sp in spans.iter().filter(|s| s.item == n && hidden(s)) {
                m.extend(sp.t.map(|t| (2.0 * base - t, TAU)));
            }
            if let Some(slot) = marks.get_mut(n) {
                *slot = Some(m);
            }
        }
        let mut out = Vec::with_capacity(spans.len());
        for sp in spans {
            let (Some(Some(m)), true) = (marks.get(sp.item), hidden(&sp)) else {
                out.push(sp);
                continue;
            };
            let [a, b] = sp.t;
            let mut cuts: Vec<f64> = Vec::new();
            for &(at, period) in m {
                let mut k = ((a - at) / period).ceil();
                while at + k * period < b {
                    let c = at + k * period;
                    if c > a {
                        cuts.push(c);
                    }
                    k += 1.0;
                }
            }
            cuts.sort_by(f64::total_cmp);
            let apart = |x: f64, y: f64| self.image_gap(sp.item, x, y).is_some_and(|g| g > pad);
            let mut from = a;
            for c in cuts {
                if c > from && apart(from, c) && apart(c, b) {
                    out.push(Open { t: [from, c], ..sp });
                    from = c;
                }
            }
            out.push(Open { t: [from, b], ..sp });
        }
        out
    }

    /// The distance between the images of item `n` at `x` and `y`.
    fn image_gap(&self, n: usize, x: f64, y: f64) -> Option<f64> {
        let item = self.items.get(n)?;
        let curve = item.curve.as_ref()?;
        let lens = self.lenses.get(item.body)?;
        let (p, _) = lens.image(curve.point(x));
        let (q, _) = lens.image(curve.point(y));
        Some(p.distance(q))
    }

    /// The image of span `sp` as parts of its pieces' images; `None` where a part cannot be
    /// formed (a conic part's weights) or the span has no image.
    fn parts(&self, sp: &Open) -> Option<Vec<Part>> {
        let item = self.items.get(sp.item)?;
        let [t0, t1] = sp.t;
        let mut out = Vec::new();
        for p in &item.pieces {
            let (lo, hi) = (p.t[0].min(p.t[1]), p.t[0].max(p.t[1]));
            if !(lo < t1 && t0 < hi) {
                continue;
            }
            let (s0, s1) = (p.map.s(t0.max(lo))?, p.map.s(t1.min(hi))?);
            let (s0, s1) = (s0.min(s1), s0.max(s1));
            let image = match p.image {
                Curve2::Line { start, end } => Curve2::Line {
                    start: start + (end - start) * s0,
                    end: start + (end - start) * s1,
                },
                Curve2::Conic {
                    start,
                    apex,
                    end,
                    weight,
                } => {
                    let (start, apex, end, weight) =
                        conic_part([start, apex, end], weight, s0, s1)?;
                    Curve2::Conic {
                        start,
                        apex,
                        end,
                        weight,
                    }
                }
                _ => return None,
            };
            out.push((image, p.sag));
        }
        (!out.is_empty()).then_some(out)
    }

    /// Each span's [`Cover`], and the budget's exhaustion if it ran out (the spans not yet
    /// covered are then drawn).
    ///
    /// # Errors
    ///
    /// [`HlrError::Stopped`].
    pub(super) fn cover(
        &mut self,
        spans: &[Open],
    ) -> Result<(Vec<Cover>, Option<Exhausted>), HlrError> {
        let pad = self.sheet_pad();
        let margin = self.image_rounding();
        let parts: Vec<Option<Vec<Part>>> = spans.iter().map(|s| self.parts(s)).collect();
        let boxes: Vec<Option<[f64; 4]>> = parts.iter().map(|p| p.as_deref().map(hull)).collect();
        let mut covers = vec![Cover::Drawn; spans.len()];
        let grid = Grid::new(spans, &boxes, pad);
        let mut found = Vec::new();
        // Only drawn spans cover, so every covered span lies within the coincidence of a
        // drawn one (never of one itself covered). Seen spans are covered only by seen
        // spans of earlier lines, hidden spans by hidden spans earlier in the list: taking
        // the seen spans first, then the rest, in the list's order, settles every coverer
        // before the spans it may cover.
        let seen = |s: &Open| matches!(s.done, Some(Visibility::Visible));
        let order = (0..spans.len())
            .filter(|&a| spans.get(a).is_some_and(seen))
            .chain((0..spans.len()).filter(|&a| spans.get(a).is_some_and(|s| !seen(s))));
        for (step, a) in order.enumerate() {
            let Some(sp) = spans.get(a) else { continue };
            if step % POLL == 0 {
                self.stop.check()?;
            }
            let (Some(Some(mine)), Some(Some(near))) = (parts.get(a), boxes.get(a)) else {
                continue;
            };
            found.clear();
            grid.near(near, &mut found);
            found.retain(|&b| {
                b != a
                    && covers.get(b) == Some(&Cover::Drawn)
                    && spans.get(b).is_some_and(|other| hides(sp, a, other, b))
                    && boxes
                        .get(b)
                        .and_then(|x| x.as_ref())
                        .is_some_and(|x| meet(x, near, pad))
            });
            if found.is_empty() {
                continue;
            }
            if let Err(e) = self.budget.charge(found.len() as u64) {
                return Ok((covers, Some(e)));
            }
            let around = [near[0] - pad, near[1] - pad, near[2] + pad, near[3] + pad];
            let mut bands: Vec<Band> = Vec::new();
            // where each candidate's bands start, to name the line drawn there
            let mut owners: Vec<(usize, usize)> = Vec::with_capacity(found.len());
            for &b in &found {
                owners.push((b, bands.len()));
                for (image, sag) in parts.get(b).and_then(Option::as_deref).unwrap_or_default() {
                    let r = pad - sag;
                    if r <= 0.0 {
                        continue;
                    }
                    match *image {
                        Curve2::Line { start, end } => bands.push((start, end, r)),
                        Curve2::Conic {
                            start,
                            apex,
                            end,
                            weight,
                        } => sub_chords(start, apex, end, weight, r, &around, 0, &mut bands),
                        _ => {}
                    }
                }
            }
            if !mine
                .iter()
                .all(|(image, sag)| part_covered(image, sag + margin, pad, &bands))
            {
                continue;
            }
            // the line of the first coverer whose bands hold the span's first point
            let Some((first, sag)) = mine
                .first()
                .and_then(|(image, sag)| Some((start_of(image)?, sag)))
            else {
                continue;
            };
            let under = owners.iter().enumerate().find_map(|(k, &(b, from))| {
                let to = owners.get(k + 1).map_or(bands.len(), |o| o.1);
                let own = bands.get(from..to)?;
                covered(first, first, own, sag + margin).then_some(b)
            });
            if let (Some(b), Some(c)) =
                (under.or_else(|| found.first().copied()), covers.get_mut(a))
                && let Some(line) = spans.get(b).map(|s| s.item)
            {
                *c = Cover::Under { line };
            }
        }
        Ok((covers, None))
    }
}

/// Whether span `sp` (at `a` in the list) lies under span `other` (at `b`) where their
/// images coincide: the pin's `hides`. The list is in the drawing's line order, each line's
/// spans in parameter order.
fn hides(sp: &Open, a: usize, other: &Open, b: usize) -> bool {
    let vis = |s: &Open| s.done.unwrap_or(Visibility::Uncertain);
    match (vis(sp), vis(other)) {
        (
            Visibility::Hidden { .. } | Visibility::Uncertain | Visibility::Pending(_),
            Visibility::Visible,
        ) => true,
        (Visibility::Visible, Visibility::Visible) => other.item < sp.item,
        (Visibility::Hidden { .. }, Visibility::Hidden { .. }) => b < a,
        _ => false,
    }
}

/// Where an image starts.
const fn start_of(image: &Curve2) -> Option<Point2> {
    match *image {
        Curve2::Line { start, .. } | Curve2::Conic { start, .. } => Some(start),
        _ => None,
    }
}

/// Whether a span is hidden.
const fn hidden(s: &Open) -> bool {
    matches!(s.done, Some(Visibility::Hidden { .. }))
}

/// Whether every point of `image` lies within the coverers' `bands`, each point's own
/// allowance `less` (the curve's sag and the rounding) taken from them. A conic arc is
/// halved into chords until each lies within an eighth of `pad` of its arc and its apex
/// projects into it (then every point of the arc lies within that of a point of the
/// chord); its chords are covered with that distance added.
fn part_covered(image: &Curve2, less: f64, pad: f64, bands: &[Band]) -> bool {
    match *image {
        Curve2::Line { start, end } => covered(start, end, bands, less),
        Curve2::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let mut chords = Vec::new();
            arc_chords(start, apex, end, weight, 0.125 * pad, 0, &mut chords)
                && chords
                    .iter()
                    .all(|&(p, q, off)| covered(p, q, bands, less + off))
        }
        _ => false,
    }
}

/// The chords of the conic arc `start, apex, end` of apex weight `w`, each with how far the
/// arc lies from it (`w / (1 + w)` of the apex's height over the chord, at most), halved
/// until that is at most `limit` and the apex projects onto the chord (so the arc, in the
/// control triangle, projects onto the chord too). False when the halving runs past
/// [`ARC_DEPTH`].
fn arc_chords(
    start: Point2,
    apex: Point2,
    end: Point2,
    w: f64,
    limit: f64,
    depth: u32,
    out: &mut Vec<Band>,
) -> bool {
    let along = end - start;
    let len2 = along.dot(along);
    let foot = if len2 > 0.0 {
        (apex - start).dot(along) / len2
    } else {
        f64::NAN
    };
    let off = w / (1.0 + w) * super::point_line(apex, start, end);
    if off <= limit && (0.0..=1.0).contains(&foot) {
        out.push((start, end, off));
        return true;
    }
    if depth >= ARC_DEPTH || w.is_nan() || w <= 0.0 {
        return false;
    }
    // halving a rational quadratic, as `sub_chords` does
    let mid = (start.to_vec() + apex.to_vec() * (2.0 * w) + end.to_vec()) / (2.0 + 2.0 * w);
    let left = (start.to_vec() + apex.to_vec() * w) / (1.0 + w);
    let right = (apex.to_vec() * w + end.to_vec()) / (1.0 + w);
    let half = (0.5 * (1.0 + w)).sqrt();
    let (mid, left, right) = (mid.to_point(), left.to_point(), right.to_point());
    arc_chords(start, left, mid, half, limit, depth + 1, out)
        && arc_chords(mid, right, end, half, limit, depth + 1, out)
}

/// The box of a span's parts' control points (a conic arc lies in its control triangle).
fn hull(parts: &[Part]) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut add = |p: Point2| {
        b[0] = b[0].min(p.x);
        b[1] = b[1].min(p.y);
        b[2] = b[2].max(p.x);
        b[3] = b[3].max(p.y);
    };
    for (image, _) in parts {
        match *image {
            Curve2::Line { start, end } => {
                add(start);
                add(end);
            }
            Curve2::Conic {
                start, apex, end, ..
            } => {
                add(start);
                add(apex);
                add(end);
            }
            _ => {}
        }
    }
    b
}

/// The spans that can cover another (seen or hidden), by the cells of a grid their boxes
/// meet: about one cell a span, at least the coincidence wide (the pin's grid in `cover`).
struct Grid {
    lo: [f64; 2],
    cell: [f64; 2],
    n: usize,
    cells: Vec<Vec<usize>>,
}

impl Grid {
    fn new(spans: &[Open], boxes: &[Option<[f64; 4]>], pad: f64) -> Self {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for b in boxes.iter().flatten() {
            lo = [lo[0].min(b[0]), lo[1].min(b[1])];
            hi = [hi[0].max(b[2]), hi[1].max(b[3])];
        }
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )] // a cell count: any rounding will do
        let n = ((spans.len() as f64).sqrt().ceil() as usize).clamp(1, 1024);
        #[allow(clippy::cast_precision_loss)]
        let k = n as f64;
        let cell = [
            ((hi[0] - lo[0]) / k).max(pad),
            ((hi[1] - lo[1]) / k).max(pad),
        ];
        let mut grid = Self {
            lo,
            cell,
            n,
            cells: vec![Vec::new(); n * n],
        };
        if !(lo[0].is_finite() && lo[1].is_finite() && cell[0].is_finite() && cell[1].is_finite()) {
            grid.cells.clear();
            return grid;
        }
        for (i, (sp, b)) in spans.iter().zip(boxes).enumerate() {
            let Some(b) = b else { continue };
            if !matches!(
                sp.done,
                Some(Visibility::Visible | Visibility::Hidden { .. })
            ) {
                continue;
            }
            let grown = [b[0] - pad, b[1] - pad, b[2] + pad, b[3] + pad];
            let ([x0, y0], [x1, y1]) = grid.range(&grown);
            for y in y0..=y1 {
                for x in x0..=x1 {
                    if let Some(c) = grid.cells.get_mut(y * n + x) {
                        c.push(i);
                    }
                }
            }
        }
        grid
    }

    /// The cells a box meets, `[x0, y0]` to `[x1, y1]`.
    fn range(&self, b: &[f64; 4]) -> ([usize; 2], [usize; 2]) {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        // clamped into the grid first
        let at = |v: f64, k: usize| {
            let (lo, cell) = (
                self.lo.get(k).copied().unwrap_or(0.0),
                self.cell.get(k).copied().unwrap_or(1.0),
            );
            (((v - lo) / cell).floor().max(0.0) as usize).min(self.n - 1)
        };
        ([at(b[0], 0), at(b[1], 1)], [at(b[2], 0), at(b[3], 1)])
    }

    /// The spans whose cells meet box `b`, each once, in order, into `out`.
    fn near(&self, b: &[f64; 4], out: &mut Vec<usize>) {
        if self.cells.is_empty() {
            return;
        }
        let ([x0, y0], [x1, y1]) = self.range(b);
        for y in y0..=y1 {
            for x in x0..=x1 {
                if let Some(c) = self.cells.get(y * self.n + x) {
                    out.extend_from_slice(c);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    }
}
