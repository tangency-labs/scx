// Written for solidcorex. Apache-2.0.
//! The nets turned about an axis that a side's pole lies on: a round about a sharp upright, a
//! quarter of a horn torus. Its middle row lies on the axis, one point to a rounding (row `PF9678`).
//!
//! The **family**: `M(u, v) = P + g(u) D(v) + c(u) a`, the axis through the pole `P` along `a`, `D` a
//! section that runs one way about it, `(c, g)` a profile that leaves the axis at the pole and runs
//! one way along one direction in each of its spans, never straight back where two of them meet. It
//! may come back to the axis at its other end, in a pole there, as the whole tube of a horn torus
//! does. Any such surface has a normal away from its poles, on one side all over:
//! `M_u x M_v = g (g' (D x D') + c' (a x D'))`, whose first part lies along the axis and whose second
//! across it. `D x D'` is not 0, so `D'` is not, and `(c', g')` is not. Where one direction serves the
//! whole profile, `M` meets itself nowhere but where a whole turn closes, for the profile is a graph
//! and the section takes one turn at most.
//! Where each span has its own, the profile may meet itself, and that is not looked for.
//!
//! [`turned_from_pole`] reads such an `M` off the net, bounds how far the stored net stands from it, and
//! proves that the stored surface keeps the normal of `M` farther than the zone from the pole. Where
//! two spans meet, it proves on the stored rows that the surface does not turn over between them
//! ([`goes_on`]): the normals of `M` from the two sides may be close to opposite there. All that is
//! a local statement: the stored surface is regular there and turns over nowhere. That it is one
//! to one is not proved. A surface of any other make is not proved, however sound it is.

use scx_num::certified::gamma;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

/// A net's rows from a side on, the stored numerators and weights.
pub(super) type Rows = [Vec<([f64; 3], f64)>];

/// How far apart the points of one row on the axis may be, of the size of what lies beside the pole
/// (the way to the next row, the first section's radius). `7e-12`: an image is taken over a face's
/// box, whose end may pass the pole by some `3e-13` in the parameter (row `PF8396`), and the row
/// beside it then stands `2 pi` times that off the axis. It only keeps rows from being cleared.
const ROW_SPREAD: f64 = 7e-12;

/// The roundings of a stored coordinate that two points of one row may differ by besides, each
/// coordinate by its own size: the image's own few.
const STORED_ROUNDINGS: usize = 16;

type Place = [Ivl; 3];

/// Whether the net `rows`, clamped Bezier spans of degree `p` from the side on and of degree `q`
/// across, the first `m` rows a point each, stands so near one turned about the axis through its
/// first two rows (see the module docs), its pole the side's, that its surface has a normal on that
/// one's side all over farther than [`ZONE_DEFAULT`] from the pole, and from one at its other end:
/// proved, from enclosures ([`Ivl`]) of the stored numerators and weights. Within the zone the rows are one point each to
/// [`ROW_SPREAD`] and the rounding of their own coordinates. Neither says that the surface meets
/// itself nowhere.
// perf: some thousand interval operations on a net of 3 x 3, on a net with a point-sized interior
// row that is no exact pole only.
pub(super) fn turned_from_pole(rows: &Rows, p: usize, q: usize, m: usize) -> bool {
    proof(rows, p, q, m).unwrap_or(false)
}

/// [`turned_from_pole`]; `None` where the net is no such one or an enclosure is not finite.
fn proof(rows: &Rows, p: usize, q: usize, m: usize) -> Option<bool> {
    let columns = rows.first()?.len();
    let sound =
        |&(n, w): &([f64; 3], f64)| w > 0.0 && w.is_finite() && n.iter().all(|x| x.is_finite());
    if m < 2
        || m > p
        || q == 0
        || rows.len() % p != 1
        || columns % q != 1 % q
        || columns <= q
        || !rows.iter().all(|r| r.len() == columns)
        || !rows.iter().flatten().all(sound)
    {
        return None;
    }
    let net = Turned::read(rows, m)?;
    if !points_to_a_rounding(rows, m, net.size)? {
        return None;
    }
    let section = Section::of(&net, q)?;
    // one direction the profile runs along throughout, or else each span's own
    let chord = |s: &[Level]| -> Option<[f64; 2]> {
        let (first, last) = (s.first()?, s.last()?);
        Some([last.c - first.c, last.g - first.g])
    };
    let whole = chord(&net.profile)?;
    let end = net.profile.len().checked_sub(p + 1)?;
    for (start, span) in net.profile.windows(p + 1).enumerate().step_by(p) {
        let low = if start == 0 { m } else { 0 };
        let high = if start == end { net.far } else { 0 };
        if low > 0 && high > 0 {
            // a pole at both its ends: no row's room is asked of it
            return None;
        }
        let error = net.error.get(start..=start + p)?;
        let mut beside = rows.get(start..=start + p)?.to_vec();
        if high > 0 {
            beside.reverse();
        }
        let points = low.max(high);
        // `None` where the span does not run along that direction
        let stands = |along| -> Option<bool> {
            let mut room = room(span, error, along, &section, q)?;
            if high > 0 {
                room.reverse();
            }
            Some(
                room.iter().skip(points).all(|r| r.normal.lo > r.off.hi)
                    && (points == 0 || within_zone(&beside, &room, points)?),
            )
        };
        // a tube that comes back to its pole runs nowhere as a whole, but for a rounding
        if stands(whole) != Some(true) && stands(chord(span)?) != Some(true) {
            return None;
        }
    }
    goes_on(rows, p, q)
}

/// Whether at no row where two spans along the profile, of degree `p`, meet, the surface runs
/// straight back over itself: nowhere on it are the normals from the two sides opposite. Each is
/// nonzero, and on the side of the family's for its own span ([`room`]), which says nothing of one
/// against the other.
///
/// Read off the stored rows, not the family's. With `H = (N, W)` the three rows about the joint, `A`
/// from the row before and `B` to the row after are `N_2 W_1 - N_1 W_2`, the surface's own
/// derivatives to either side times something positive, and `T` the one along the row. The normals
/// `A x T` and `B x T` are both across `T`, so they are opposite only where `(A x T) . (B x T)` is
/// below 0 and `A . (B x T)` is 0. Along each span of the row one of the two products is shown to
/// rule that out: the first above 0 throughout, or the second of one sign.
// perf: some thousand interval operations for each joint and span across, and up to 30 times that
// where the answer is no.
fn goes_on(rows: &Rows, p: usize, q: usize) -> Option<bool> {
    for k in (p..rows.len() - 1).step_by(p) {
        let about = rows.get(k - 1..=k + 1)?;
        let origin = from(rows.get(k)?.first()?, [0.0; 3]).map(Ivl::mid);
        for start in (0..rows.get(k)?.len() - 1).step_by(q) {
            let three = about
                .iter()
                .map(|row| {
                    let span = row.get(start..=start + q)?;
                    Some(
                        (span.iter())
                            .map(|&(n, w)| {
                                let [x, y, z] = n.map(Ivl::from);
                                let [a, b, c] = origin.map(|o| Ivl::from(o) * Ivl::from(w));
                                [x - a, y - b, z - c, Ivl::from(w)]
                            })
                            .collect(),
                    )
                })
                .collect::<Option<Vec<Vec<[Ivl; 4]>>>>()?;
            if !never_opposite(&three, HALVINGS)? {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// How often a piece of a joint's row is halved where neither product is decided on it.
const HALVINGS: usize = 4;

/// [`goes_on`] on one Bezier piece of the three rows, homogeneous points each.
fn never_opposite(three: &[Vec<[Ivl; 4]>], halvings: usize) -> Option<bool> {
    let [before, at, after] = three else {
        return None;
    };
    let q = at.len() - 1;
    let part = |row: &[[Ivl; 4]], i: usize| -> Option<Vec<Ivl>> {
        row.iter().map(|h| h.get(i).copied()).collect()
    };
    let from_to = |s: &[[Ivl; 4]], t: &[[Ivl; 4]]| -> Option<[Vec<Ivl>; 3]> {
        let (sw, tw) = (part(s, 3)?, part(t, 3)?);
        let one = |i| minus(&times(&part(t, i)?, &sw)?, &times(&part(s, i)?, &tw)?);
        Some([one(0)?, one(1)?, one(2)?])
    };
    let (a, b) = (from_to(before, at)?, from_to(at, after)?);
    let along = |i: usize| {
        turning(q, |k, l| {
            let (s, t) = (at.get(k)?, at.get(l)?);
            Some(*t.get(i)? * s[3] - *s.get(i)? * t[3])
        })
    };
    let t = [along(0)?, along(1)?, along(2)?];
    let (m, n) = (cross(&a, &t)?, cross(&b, &t)?);
    let side = dot(&a, &n)?;
    if dot(&m, &n)?.iter().all(|x| x.lo > 0.0)
        || side.iter().all(|x| x.lo > 0.0)
        || side.iter().all(|x| x.hi < 0.0)
    {
        return Some(true);
    }
    let Some(left) = halvings.checked_sub(1) else {
        return Some(false);
    };
    let halves: Vec<_> = three.iter().map(|row| halved(row)).collect();
    for half in [0, 1] {
        let piece = (halves.iter())
            .map(|h| h.get(half).cloned())
            .collect::<Option<Vec<_>>>()?;
        if !never_opposite(&piece, left)? {
            return Some(false);
        }
    }
    Some(true)
}

/// The two halves of a Bezier curve's points.
fn halved(points: &[[Ivl; 4]]) -> [Vec<[Ivl; 4]>; 2] {
    let mut row = points.to_vec();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        low.push(first);
        high.push(last);
        row = (row.iter().zip(row.iter().skip(1)))
            .map(|(s, t)| {
                let ([a, b, c, d], [e, f, g, h]) = (*s, *t);
                [a + e, b + f, c + g, d + h].map(|x| x * Ivl::from(0.5))
            })
            .collect();
    }
    high.reverse();
    [low, high]
}

/// The Bernstein coefficients of a product of two polynomials given by theirs, each finite.
fn times(a: &[Ivl], b: &[Ivl]) -> Option<Vec<Ivl>> {
    let (m, n) = (a.len().checked_sub(1)?, b.len().checked_sub(1)?);
    let (cm, cn, whole) = (choose(m)?, choose(n)?, choose(m + n)?);
    (0..=m + n)
        .map(|l| {
            let mut sum = Ivl::from(0.0);
            for i in l.saturating_sub(n)..=l.min(m) {
                sum = sum + *cm.get(i)? * *cn.get(l - i)? * *a.get(i)? * *b.get(l - i)?;
            }
            finite(sum / *whole.get(l)?)
        })
        .collect()
}

fn minus(a: &[Ivl], b: &[Ivl]) -> Option<Vec<Ivl>> {
    a.iter().zip(b).map(|(&x, &y)| finite(x - y)).collect()
}

fn cross([a, b, c]: &[Vec<Ivl>; 3], [x, y, z]: &[Vec<Ivl>; 3]) -> Option<[Vec<Ivl>; 3]> {
    Some([
        minus(&times(b, z)?, &times(c, y)?)?,
        minus(&times(c, x)?, &times(a, z)?)?,
        minus(&times(a, y)?, &times(b, x)?)?,
    ])
}

fn dot([a, b, c]: &[Vec<Ivl>; 3], [x, y, z]: &[Vec<Ivl>; 3]) -> Option<Vec<Ivl>> {
    let (s, t, u) = (times(a, x)?, times(b, y)?, times(c, z)?);
    (s.iter().zip(&t).zip(&u))
        .map(|((&s, &t), &u)| finite(s + t + u))
        .collect()
}

/// The largest of the magnitudes, each of them finite.
fn most(x: impl IntoIterator<Item = Ivl>) -> Option<Ivl> {
    let mut most = 0.0_f64;
    for x in x {
        most = most.max(finite(x)?.mag());
    }
    Some(Ivl::from(most))
}

/// The least of the lower ends, each enclosure finite.
fn least(x: impl IntoIterator<Item = Ivl>) -> Option<Ivl> {
    let mut least = f64::INFINITY;
    for x in x {
        least = least.min(finite(x)?.lo);
    }
    finite(Ivl::from(least))
}

fn finite(x: Ivl) -> Option<Ivl> {
    x.is_finite().then_some(x)
}

fn length<const N: usize>(x: [Ivl; N]) -> Ivl {
    x.into_iter()
        .fold(Ivl::from(0.0), |s, x| s + x.square())
        .sqrt()
}

/// The point of a stored numerator and weight, from `origin`.
fn from(&(n, w): &([f64; 3], f64), origin: [f64; 3]) -> Place {
    let [x, y, z] = n.map(|x| Ivl::from(x) / Ivl::from(w));
    let [a, b, c] = origin.map(Ivl::from);
    [x - a, y - b, z - c]
}

/// Whether each of the first `m` rows is one point to a rounding: its points apart, coordinate by
/// coordinate, by no more than [`ROW_SPREAD`] of `size` and [`STORED_ROUNDINGS`] of that coordinate
/// at those points. Nothing farther off grants room.
fn points_to_a_rounding(rows: &Rows, m: usize, size: f64) -> Option<bool> {
    for row in rows.iter().take(m) {
        if !one_to_a_rounding(row.iter(), size)? {
            return Some(false);
        }
    }
    Some(true)
}

/// [`points_to_a_rounding`] of one row's points.
fn one_to_a_rounding<'a>(
    points: impl Iterator<Item = &'a ([f64; 3], f64)>,
    size: f64,
) -> Option<bool> {
    let at: Vec<Place> = points.map(|q| from(q, [0.0; 3])).collect();
    for i in 0..3 {
        let own = || at.iter().filter_map(|q| q.get(i).copied());
        let stored = most(own())?.hi;
        let lo = own().map(|x| x.lo).fold(f64::INFINITY, f64::min);
        let hi = own().map(|x| x.hi).fold(f64::NEG_INFINITY, f64::max);
        if hi - lo > ROW_SPREAD * size + gamma(STORED_ROUNDINGS) * stored {
            return Some(false);
        }
    }
    Some(true)
}

/// A row of the family's net: its weight, its height along the axis and its section's scale.
#[derive(Clone, Copy)]
struct Level {
    a: f64,
    c: f64,
    g: f64,
}

/// A column of the family's net: its weight and its section's point.
#[derive(Clone, Copy)]
struct Spoke {
    b: f64,
    d: [f64; 2],
}

/// The family's net read off the stored one: homogeneous points `a b (g D, c, 1)`, `a` 1 at the pole
/// and `b` 1 at the first column, in coordinates about the axis that one linear map gives, the way
/// to the second row 1 long. Plain numbers, an exact surface of the family whatever they are; `error`
/// is how far the stored net, so mapped, is from it.
struct Turned {
    profile: Vec<Level>,
    spokes: Vec<Spoke>,
    /// The most any point of the row stands off, a length in the four homogeneous coordinates.
    error: Vec<Ivl>,
    /// The lesser of the way to the second row and the first section's least radius.
    size: f64,
    /// How many rows at the other end lie on the axis too, a point each to a rounding: a pole there.
    far: usize,
}

impl Turned {
    fn read(rows: &Rows, m: usize) -> Option<Self> {
        let side = rows.first()?.first()?;
        let pole = from(side, [0.0; 3]).map(Ivl::mid);
        let whole = Ivl::from(side.1);
        let vec = |x: Place| {
            let [x, y, z] = x.map(Ivl::mid);
            Vec3::new(x, y, z)
        };
        let up = vec(from(rows.get(1)?.first()?, pole));
        let long = up.length();
        let axis = up * (1.0 / long);
        // the coordinate direction the axis is least along
        let other = [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .min_by(|a, b| a.dot(axis).abs().total_cmp(&b.dot(axis).abs()))?;
        let across = other.cross(axis);
        let e1 = across * (1.0 / across.length());
        let e2 = axis.cross(e1);
        // the section runs the positive way in the map's coordinates, whichever way it runs in space
        let seen = |q: &([f64; 3], f64)| {
            let p = vec(from(q, pole));
            [p.dot(e1), p.dot(e2)]
        };
        let section = rows.get(m)?;
        let ([x, y], [z, w]) = (seen(section.first()?), seen(section.get(1)?));
        let e2 = if x * w - y * z < 0.0 { -e2 } else { e2 };
        let map = [e1, e2, axis].map(|e| e * (1.0 / long));
        // linear and one to one: a normal is one before the map where it is after it
        let [[a, b, c], [d, e, f], [g, h, i]] = map.map(|e| [e.x, e.y, e.z].map(Ivl::from));
        let volume = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
        if !(volume.is_finite() && volume.mig() > 0.0) {
            return None;
        }
        let place = |q| -> Place {
            let [x, y, z] = from(q, pole);
            map.map(|e| x * Ivl::from(e.x) + y * Ivl::from(e.y) + z * Ivl::from(e.z))
        };
        let weight = |w: f64| Ivl::from(w) / whole;
        let heaviest = Ivl::from(section.first()?.1);
        let mut spokes: Vec<Spoke> = section
            .iter()
            .map(|q| {
                let [x, y, _] = place(q);
                Spoke {
                    b: (Ivl::from(q.1) / heaviest).mid(),
                    d: [x.mid(), y.mid()],
                }
            })
            .collect();
        let radius = spokes
            .iter()
            .map(|s| fmath::hypot(s.d[0], s.d[1]))
            .fold(f64::INFINITY, f64::min);
        let size = long * radius.min(1.0);
        let [x0, y0] = spokes.first()?.d;
        // a section that ends where it begins to a rounding closes in the family's net; `error` has the
        // difference
        if one_to_a_rounding([section.first()?, section.last()?].into_iter(), size)? {
            spokes.last_mut()?.d = [x0, y0];
        }
        // the rows of a pole at the other end, which the tube of a whole ring comes back to
        let mut far = 0;
        for row in rows.iter().skip(m + 1).rev() {
            let [x, y, _] = place(row.first()?).map(Ivl::mid);
            if fmath::hypot(x, y) > ROW_SPREAD * radius || !one_to_a_rounding(row.iter(), size)? {
                break;
            }
            far += 1;
        }
        let mut profile = Vec::with_capacity(rows.len());
        let mut error = Vec::with_capacity(rows.len());
        for (k, row) in rows.iter().enumerate() {
            let first = row.first()?;
            let [x, y, z] = place(first).map(Ivl::mid);
            let level = Level {
                a: weight(first.1).mid(),
                c: if k == 0 { 0.0 } else { z },
                g: if k < m || k + far >= rows.len() {
                    0.0
                } else {
                    (x * x0 + y * y0) / (x0 * x0 + y0 * y0)
                },
            };
            let off = row.iter().zip(&spokes).map(|(q, spoke)| {
                let [x, y, z] = place(q);
                let w = weight(q.1);
                let [u, v, h, s] = homogeneous(level, *spoke);
                length([w * x - u, w * y - v, w * z - h, w - s])
            });
            error.push(most(off)?);
            profile.push(level);
        }
        Some(Self {
            profile,
            spokes,
            error,
            size,
            far,
        })
    }
}

/// The homogeneous point of a row and a column of the family's net.
fn homogeneous(row: Level, column: Spoke) -> [Ivl; 4] {
    let w = Ivl::from(row.a) * Ivl::from(column.b);
    let [x, y] = column.d.map(|x| w * Ivl::from(row.g) * Ivl::from(x));
    [x, y, w * Ivl::from(row.c), w]
}

/// The Bernstein coefficients, one less than twice the degree of them, of `A(t) x B(t)` for the two
/// halves `A` and `B` of a Bezier curve's points (all but its last, all but its first) and a product
/// `term(i, j)` of points `i` and `j` that changes sign with their order. For homogeneous points `N`
/// of degree `n`, `N x N' = n A x B`.
fn turning(n: usize, term: impl Fn(usize, usize) -> Option<Ivl>) -> Option<Vec<Ivl>> {
    let (part, whole) = (choose(n - 1)?, choose(2 * n - 2)?);
    (0..=2 * n - 2)
        .map(|l| {
            let mut sum = Ivl::from(0.0);
            for i in l.saturating_sub(n - 1)..=l.min(n - 1) {
                let share = *part.get(i)? * *part.get(l - i)?;
                // the point with itself has none
                if i != l - i + 1 {
                    sum = sum + share * term(i, l - i + 1)?;
                }
            }
            finite(sum / *whole.get(l)?)
        })
        .collect()
}

/// The binomials `C(n, k)`.
fn choose(n: usize) -> Option<Vec<Ivl>> {
    let mut row = vec![Ivl::from(1.0)];
    for k in 0..n {
        #[allow(clippy::cast_precision_loss)]
        let (up, down) = ((n - k) as f64, (k + 1) as f64);
        row.push(finite(*row.last()? * Ivl::from(up) / Ivl::from(down))?);
    }
    Some(row)
}

#[allow(clippy::cast_precision_loss)]
fn count(n: usize) -> Ivl {
    Ivl::from(n as f64)
}

/// What the proof asks of the section, over all its spans, `b` its weight and `D = N / b`.
struct Section {
    /// At least `b` and at most it.
    b: [Ivl; 2],
    /// At most `|D|`.
    wide: Ivl,
    /// At most `|b' / b|`.
    uneven: Ivl,
    /// At most `|b D'|`.
    speed: Ivl,
    /// At least `b^2 |D x D'|`, above 0.
    turn: Ivl,
}

impl Section {
    /// `None` where it does not run one way about the axis, one turn at most.
    fn of(net: &Turned, q: usize) -> Option<Self> {
        let spokes = &net.spokes;
        let b = || spokes.iter().map(|s| Ivl::from(s.b));
        let n = |s: &Spoke| s.d.map(|x| Ivl::from(s.b) * Ivl::from(x));
        let (thin, thick) = (least(b())?, most(b())?);
        if thin.lo <= 0.0 {
            return None;
        }
        let steps = || spokes.iter().zip(spokes.iter().skip(1));
        let uneven = most(steps().map(|(s, t)| Ivl::from(t.b) - Ivl::from(s.b)))?;
        let uneven = finite(count(q) * uneven / thin)?;
        let moved = most(steps().map(|(s, t)| {
            let ([x, y], [z, w]) = (n(s), n(t));
            length([z - x, w - y])
        }))?;
        let reach = most(spokes.iter().map(|s| length(n(s))))?;
        let mut turn = Ivl::from(f64::INFINITY);
        for span in spokes.windows(q + 1).step_by(q) {
            let terms = turning(q, |i, j| {
                let ([x, y], [z, w]) = (n(span.get(i)?), n(span.get(j)?));
                Some(x * w - y * z)
            })?;
            turn = Ivl::from(turn.lo.min(least(terms)?.lo));
        }
        let turn = finite(count(q) * turn)?;
        if turn.lo <= 0.0 {
            return None;
        }
        one_turn_at_most(spokes, q)?;
        Some(Self {
            b: [thin, thick],
            wide: most(spokes.iter().map(|s| length(s.d.map(Ivl::from))))?,
            uneven,
            speed: finite(count(q) * moved + uneven * reach)?,
            turn,
        })
    }
}

/// Where a span of the section ends against half a turn, as an angle from the section's first ray
/// the way it runs.
enum End {
    /// Above 0 and under half a turn.
    Before,
    /// Above a quarter and under three quarters of a turn: too near the half to tell the side.
    About,
    /// Above half a turn and under a whole one.
    Past,
}

/// Proves that the section through `spokes`, spans of degree `q`, goes round the axis once at most,
/// given that it turns the positive way all along (so it is nowhere on the axis). `None` where it
/// does not, or is not proved to, as where a point of its net is on the axis and has no direction.
///
/// The points of each span are shown to stand in one open half plane bounded by a line through the
/// axis. The span then stands in it too, and turns by more than 0 and less than half a turn. So
/// each end is under half a turn past the one before, and the signs of its cross and dot product
/// with the first ray tell where it is ([`End`]). A whole turn is the first ray itself, the same numbers
/// ([`Turned::read`] makes them so where the stored ones differ by a rounding), and the section's last
/// end only.
fn one_turn_at_most(spokes: &[Spoke], q: usize) -> Option<()> {
    let dot = |[x, y]: [f64; 2], [z, w]: [f64; 2]| {
        Ivl::from(x) * Ivl::from(z) + Ivl::from(y) * Ivl::from(w)
    };
    let (first, last) = (spokes.first()?.d, spokes.len() - 1);
    let left = [-first[1], first[0]];
    let mut at = End::Before;
    for (start, span) in spokes.windows(q + 1).enumerate().step_by(q) {
        let end = span.last()?.d;
        let unit = |d: [f64; 2]| d.map(|x| x / fmath::hypot(d[0], d[1]));
        let ([x, y], [z, w]) = (unit(span.first()?.d), unit(end));
        // any direction serves, if it proves itself
        let middle = [x + z, y + w];
        if !middle.iter().all(|x| x.is_finite()) || !span.iter().all(|s| dot(middle, s.d).lo > 0.0)
        {
            return None;
        }
        let (side, ahead) = (dot(left, end), dot(first, end));
        at = match at {
            End::Before if side.lo > 0.0 => End::Before,
            _ if side.hi < 0.0 => End::Past,
            End::Before | End::About if ahead.hi < 0.0 => End::About,
            End::About | End::Past if start + q == last && end == first => {
                return Some(());
            }
            _ => return None,
        };
    }
    Some(())
}

/// A row's part in the inequality: the family's normal at least, the stored net's error in it at
/// most, each times the row's basis function.
struct Room {
    normal: Ivl,
    off: Ivl,
}

/// The inequality of one span of the profile, row by row: where the sum of the rows' `normal`, each
/// times its basis function, is above that of their `off`, the stored surface's normal is on the
/// side of the family's.
///
/// With homogeneous points `H = (N, W)` of a surface, `W^3 S_u x S_v` is the spatial part of the
/// product `[H, H_u, H_v]` of three vectors in four dimensions, which is no longer than the product
/// of their lengths. For the family it is at least `G least`, `G` the sum of `B_k a_k g_k` and
/// `least` the least of `b`, of `a^2 |(c', g')|`, of `b^2 |D x D'|` and of `min(1, 1 / |D|)`, for
/// `|D'| >= |D x D'| / |D|`. The stored points are `H + h`, `h` in the span at most the sum `E` of
/// `B_k error_k`, `h_v` at most `2 q E` and `h_u` at most `2 p` times the largest error. And
/// `H_v = (b' / b) H + G b D'`, the first part along `H`, so
///
/// - `[h, H_u, H_v]` is at most `E |H_u| (|b' / b| |H| + G |b D'|)`,
/// - `[H + h, h_u, H_v]` at most `E |h_u| |b' / b| |H| + G |H + h| |h_u| |b D'|`,
/// - `[H + h, H_u + h_u, h_v]` at most `|H + h| |H_u + h_u| 2 q E`,
///
/// which is all the change there is.
fn room(
    span: &[Level],
    error: &[Ivl],
    along: [f64; 2],
    section: &Section,
    q: usize,
) -> Option<Vec<Room>> {
    let p = span.len().checked_sub(1)?;
    // a^2 (c', g') along the profile's direction
    let steps = turning(p, |i, j| {
        let (s, t) = (span.get(i)?, span.get(j)?);
        let way = (Ivl::from(t.c) - Ivl::from(s.c)) * Ivl::from(along[0])
            + (Ivl::from(t.g) - Ivl::from(s.g)) * Ivl::from(along[1]);
        Some(Ivl::from(s.a) * Ivl::from(t.a) * way)
    })?;
    let rise = finite(count(p) * least(steps)? / length(along.map(Ivl::from)))?;
    if rise.lo <= 0.0 {
        return None;
    }
    let [thin, thick] = section.b;
    let narrow = Ivl::from((Ivl::from(1.0) / section.wide).lo.min(1.0));
    let least = finite(thin * rise * section.turn * narrow)?;
    // |H| <= a b |(g |D|, c, 1)| at the rows, and so |H_u| from the rows' steps
    let row = |s: &Level| {
        [
            section.wide * Ivl::from(s.g),
            Ivl::from(s.c),
            Ivl::from(1.0),
        ]
        .map(|x| Ivl::from(s.a) * x)
    };
    let size = finite(thick * most(span.iter().map(|s| length(row(s))))?)?;
    let step = most(span.iter().zip(span.iter().skip(1)).map(|(s, t)| {
        let ([x, y, z], [u, v, w]) = (row(s), row(t));
        length([u - x, v - y, w - z])
    }))?;
    let run = finite(thick * count(p) * step)?;
    let worst = most(error.iter().copied())?;
    let run_off = finite(Ivl::from(2.0) * count(p) * worst)?;
    let near = size + worst;
    let per_error =
        finite((run + run_off) * (section.uneven * size + Ivl::from(2.0) * count(q) * near))?;
    let per_width = finite(section.speed * (run * worst + near * run_off))?;
    span.iter()
        .zip(error)
        .map(|(s, &e)| {
            Some(Room {
                normal: finite(Ivl::from(s.a) * Ivl::from(s.g) * (least - per_width))?,
                off: finite(per_error * e)?,
            })
        })
        .collect()
}

/// Whether the inequality of a side's span ([`room`]), its rows from the side on and the first `m` of
/// them on the axis, holds everywhere farther than [`ZONE_DEFAULT`] from the pole.
///
/// At `x = t / (1 - t)` row `k` counts `C(p, k) x^k`. The rows left have the higher powers, each with
/// room of its own, so where the inequality holds at one `x` it does at every greater one. Up to
/// that `x` the span is no farther from the pole than the sum of `C(p, k) x^k` times the row's largest
/// weight against the side's and its farthest point.
fn within_zone(rows: &Rows, room: &[Room], m: usize) -> Option<bool> {
    let side = rows.first()?;
    let pole = side.first()?;
    let center = from(pole, [0.0; 3]);
    let binomials = choose(rows.len() - 1)?;
    let mut far = Vec::with_capacity(rows.len());
    for (k, (row, &c)) in rows.iter().zip(&binomials).enumerate() {
        let away = most(row.iter().map(|q| {
            let ([x, y, z], [a, b, c]) = (from(q, [0.0; 3]), center);
            length([x - a, y - b, z - c])
        }))?;
        let share = row
            .iter()
            .zip(side)
            .map(|(q, s)| Ivl::from(q.1) / Ivl::from(s.1));
        // the side's own share is 1 at most
        let heaviest = if k == 0 { Ivl::from(1.0) } else { most(share)? };
        far.push(finite(c * heaviest * away)?);
    }
    let sum = |x: f64, terms: &mut dyn DoubleEndedIterator<Item = Ivl>| {
        terms
            .rev()
            .fold(Ivl::from(0.0), |s, t| s * Ivl::from(x) + t)
    };
    let mut x = 1.0;
    while x > f64::MIN_POSITIVE && sum(x, &mut far.iter().copied()).hi > ZONE_DEFAULT {
        x *= 0.9;
    }
    let mut terms = room.iter().zip(&binomials).enumerate().map(|(k, (r, &c))| {
        let normal = if k < m { Ivl::from(0.0) } else { r.normal };
        c * (normal - r.off)
    });
    let left = finite(sum(x, &mut terms))?;
    let off = finite(sum(x, &mut far.iter().copied()))?;
    Some(left.lo > 0.0 && off.hi <= ZONE_DEFAULT)
}
