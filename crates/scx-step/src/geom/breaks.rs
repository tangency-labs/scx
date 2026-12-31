// Written for solidcorex (PF1637). Apache-2.0.
//! Knots a file repeats `degree + 1` times strictly inside a spline's domain, *breaks*:
//! the kernel's splines are continuous inside their domain (a break is a split, not a curve;
//! 04, 11-27 scx-nurbs ruling 2), but a writer gives a chain of Bézier pieces this way, the
//! last control point of one piece and the first of the next the same point.
//!
//! At a break whose two control lines either side are one line, one knot copy and one line
//! are dropped: the same spline, now C0 there (its pieces either side keep their knots and
//! points, the shared point their joint). Where the two lines differ, they are made their
//! mean in homogeneous form, which moves the spline by a bound the caller weighs against its
//! accuracy ([`Joined::moved`], the bound `closed_within` uses for a surface's end lines).
//! Lines farther apart are a real jump, which the caller leaves for the kernel's typed
//! `NurbsError::Multiplicity` refusal.
//!
//! A run of `degree + 1 + k` copies (`k > 0`) holds `k` control lines whose basis functions
//! have no support (all their knots are the one value): they never reach the spline, so they
//! are dropped with `k` knot copies, exactly, which leaves a break of `degree + 1`, joined as
//! above. The pin's IGES route averages them into the break's mean instead, which moves the
//! joint by however far they lie from it; here the spline as written is kept.
//!
//! The pin keeps such a spline whole: its STEP reader allows interior multiplicity up to
//! `degree + 1` (`solidcore-step` `read::knots`) and NLib evaluates it one-sided; its IGES
//! route (`N_IgesCorrectCrvKnots` / `N_IgesCorrectSrfKnots`, `nurbs::iges::correct_dir`)
//! makes the two points their mean, as here, with no bound and no accuracy check. scx-iges
//! restates a file as STEP, so both readers come here.

/// A control line in homogeneous form: each point `[x w, y w, z w, w]`.
pub(crate) type Line = Vec<[f64; 4]>;

/// A spline's lines along one parameter, with the breaks joined.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Joined {
    /// The full knot vector, one copy of each break's knot dropped.
    pub knots: Vec<f64>,
    /// The control lines, each break's two lines made one.
    pub lines: Vec<Line>,
    /// How many breaks were joined.
    pub count: usize,
    /// The greatest distance between two points made one.
    pub gap: f64,
    /// The greatest difference between two weights made one.
    pub weights: f64,
}

impl Joined {
    /// Whether every joined pair was one line already, weights included: the spline is the
    /// written one, exactly.
    pub(crate) fn is_exact(&self) -> bool {
        self.gap == 0.0 && self.weights == 0.0
    }

    /// The bound on how far the spline moved: the mean moves each control point by at most
    /// half the gap, so the spline by no more (its points are convex combinations of them),
    /// and halving a weight difference moves it by at most half of it times `size` (the
    /// control net's size) over `least_weight` (its least weight); the bound
    /// `closed_within` uses for a surface's end lines.
    pub(crate) fn moved(&self, size: f64, least_weight: f64) -> f64 {
        0.5 * self.gap + 0.5 * self.weights * size / least_weight
    }
}

/// The index in `knots` of the first copy of each break and its run's length, in increasing
/// order: a run of at least `degree + 1` equal knots strictly inside
/// `[knots[degree], knots[len - 1 - degree]]`.
fn breaks(knots: &[f64], degree: usize) -> Vec<(usize, usize)> {
    let Some(last) = knots.len().checked_sub(1 + degree) else {
        return Vec::new();
    };
    let (Some(&low), Some(&high)) = (knots.get(degree), knots.get(last)) else {
        return Vec::new();
    };
    let mut found = Vec::new();
    let mut i = 0;
    while let Some(&k) = knots.get(i) {
        let run = knots
            .get(i..)
            .map_or(0, |r| r.iter().take_while(|&&x| x == k).count());
        if run > degree && low < k && k < high {
            found.push((i, run));
        }
        i += run.max(1);
    }
    found
}

/// Whether the full knot vector `knots` of `degree` has a break: the cheap test before any
/// control line is copied.
pub(crate) fn any(knots: &[f64], degree: usize) -> bool {
    !breaks(knots, degree).is_empty()
}

/// `lines` on the full knot vector `knots` of `degree`, each break joined; `None` where there
/// is no break, or the knots and lines do not fit (the kernel's constructor refuses those).
///
/// At a break whose copies start at index `s`, the curve's limit from the left is line
/// `s - 1` and from the right line `s`; the pieces either side read only those lines and the
/// knots up to the break's copies, so dropping one copy and putting their mean in both places
/// leaves every other piece as written. A longer run first loses its lines `s..s + k` (no
/// support) and `k` knot copies (module docs).
pub(crate) fn join(knots: &[f64], degree: usize, lines: &[Line]) -> Option<Joined> {
    if degree == 0 || knots.len() != lines.len() + degree + 1 {
        return None;
    }
    let found = breaks(knots, degree);
    if found.is_empty() {
        return None;
    }
    // One pass from the first break: `from` is the first line, and the first knot, not yet taken.
    let mut from = 0;
    let (mut new_knots, mut new_lines) = (Vec::new(), Vec::<Line>::new());
    let (mut gap, mut weights) = (0.0_f64, 0.0_f64);
    for &(s, run) in &found {
        new_lines.extend_from_slice(lines.get(from..s)?);
        new_knots.extend_from_slice(knots.get(from..s)?);
        // The lines without support, and as many knot copies, are left out.
        let right_at = s + (run - (degree + 1));
        let right = lines.get(right_at)?;
        // Two breaks have `degree + 1` lines between them, so it is this break's own.
        let line = new_lines.last_mut()?;
        if line.len() != right.len() {
            return None;
        }
        for (a, b) in line.iter_mut().zip(right) {
            let (pa, pb) = (point(a), point(b));
            gap = gap.max(distance(pa, pb));
            weights = weights.max((a[3] - b[3]).abs());
            *a = [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
                0.5 * (a[3] + b[3]),
            ];
        }
        from = right_at + 1;
    }
    new_lines.extend_from_slice(lines.get(from..)?);
    new_knots.extend_from_slice(knots.get(from..)?);
    Some(Joined {
        knots: new_knots,
        lines: new_lines,
        count: found.len(),
        gap,
        weights,
    })
}

/// The homogeneous point `h` in Euclidean form.
fn point(h: &[f64; 4]) -> [f64; 3] {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// `points` with `weights` (1 where none) in homogeneous form.
pub(crate) fn homogeneous(points: &[[f64; 3]], weights: Option<&[f64]>) -> Line {
    points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = weights.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
            [p[0] * w, p[1] * w, p[2] * w, w]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(p: [f64; 3]) -> Line {
        vec![[p[0], p[1], p[2], 1.0]]
    }

    #[test]
    fn a_break_is_found_only_strictly_inside_at_degree_plus_one() {
        // Cubic: clamped ends of 4, a break of 4 at 1, a C0 joint of 3 at 2.
        let k = [0., 0., 0., 0., 1., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.];
        assert_eq!(breaks(&k, 3), vec![(4, 4)]);
        assert!(breaks(&[0., 0., 1., 1.], 1).is_empty());
    }

    #[test]
    fn equal_lines_join_exactly() {
        // Two linear pieces [0,1] and [1,2], the joint written twice.
        let lines = [[0., 0., 0.], [1., 0., 0.], [1., 0., 0.], [1., 1., 0.]].map(line);
        let j = join(&[0., 0., 1., 1., 2., 2.], 1, &lines).unwrap();
        assert!(j.is_exact());
        assert_eq!(j.count, 1);
        assert_eq!(j.knots, vec![0., 0., 1., 2., 2.]);
        assert_eq!(
            j.lines,
            [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.]]
                .map(line)
                .to_vec()
        );
    }

    #[test]
    fn apart_lines_join_at_their_mean_with_the_bound() {
        let lines = [[0., 0., 0.], [1., 0., 0.], [1., 2e-6, 0.], [1., 1., 0.]].map(line);
        let j = join(&[0., 0., 1., 1., 2., 2.], 1, &lines).unwrap();
        assert!(!j.is_exact());
        assert_eq!(j.gap, 2e-6);
        assert_eq!(j.moved(1.0, 1.0), 1e-6);
        assert_eq!(j.lines.get(1), Some(&line([1., 1e-6, 0.])));
    }

    #[test]
    fn lines_without_support_are_dropped_exactly() {
        // Linear, a run of 3 at 1: line 2 has knots [1, 1, 1], no support. The pin's mean of
        // lines 1..=3 would move the joint to (1, 1/3, 0); the spline never reads line 2.
        let lines = [
            [0., 0., 0.],
            [1., 0., 0.],
            [5., 1., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
        ]
        .map(line);
        let j = join(&[0., 0., 1., 1., 1., 2., 2.], 1, &lines).unwrap();
        assert!(j.is_exact());
        assert_eq!(j.count, 1);
        assert_eq!(j.knots, vec![0., 0., 1., 2., 2.]);
        assert_eq!(
            j.lines,
            [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.]]
                .map(line)
                .to_vec()
        );
        // Quadratic, a run of 5 at 1 (two lines without support), the lines either side apart.
        let lines = [
            [0., 0., 0.],
            [0.5, 0., 0.],
            [1., 0., 0.],
            [7., 7., 7.],
            [8., 8., 8.],
            [1., 2e-6, 0.],
            [1.5, 1., 0.],
            [2., 1., 0.],
        ]
        .map(line);
        let k = [0., 0., 0., 1., 1., 1., 1., 1., 2., 2., 2.];
        let j = join(&k, 2, &lines).unwrap();
        assert_eq!(j.knots, vec![0., 0., 0., 1., 1., 2., 2., 2.]);
        assert_eq!(j.gap, 2e-6);
        assert_eq!(j.lines.len(), 5);
        assert_eq!(j.lines.get(2), Some(&line([1., 1e-6, 0.])));
    }

    #[test]
    fn many_breaks_join_each_with_its_own_lines() {
        // Linear pieces [i, i + 1], each written with its own two ends; every third joint has a
        // line without support besides, and every fifth is 2e-6 wide.
        const PIECES: u32 = 200_000;
        let (mut knots, mut lines) = (vec![0.0], Vec::new());
        let (mut joined_knots, mut joined_lines) = (vec![0.0], Vec::new());
        for i in 0..=PIECES {
            let x = f64::from(i);
            let inside = 0 < i && i < PIECES;
            let wide = if inside && i % 5 == 0 { 2e-6 } else { 0.0 };
            knots.push(x);
            lines.push(line([x, 0., 0.]));
            if inside {
                knots.push(x);
                if i % 3 == 0 {
                    knots.push(x);
                    lines.push(line([x, 7., 7.]));
                }
                lines.push(line([x, wide, 0.]));
            }
            joined_knots.push(x);
            joined_lines.push(line([x, 0.5 * wide, 0.]));
        }
        knots.push(f64::from(PIECES));
        joined_knots.push(f64::from(PIECES));
        let j = join(&knots, 1, &lines).unwrap();
        assert_eq!(j.count, PIECES as usize - 1);
        assert_eq!((j.gap, j.weights), (2e-6, 0.0));
        assert_eq!(j.knots, joined_knots);
        assert_eq!(j.lines, joined_lines);
    }

    #[test]
    fn no_break_or_misfit_is_none() {
        let lines = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.]].map(line);
        assert_eq!(join(&[0., 0., 1., 2., 2.], 1, &lines), None);
        assert_eq!(join(&[0., 0., 1., 1., 2., 2.], 1, &lines), None);
    }
}
