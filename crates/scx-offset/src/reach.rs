// Written for solidcorex. Apache-2.0.
//! How far an offset of a convex body of planes reaches (research 80 `OF3a`, the reach).
//!
//! A convex solid bounded by planes is the intersection of its faces' half-spaces
//! `n_i . x <= h_i`, with `n_i` the outward unit normal. Offsetting face `i` by `d_i` away
//! from the material moves its plane to `h_i + d_i`, and the offset with extended joins is
//! the intersection of the moved half-spaces, whatever the topology becomes. That holds a
//! solid exactly when the largest ball inside it has a positive radius:
//!
//! ```text
//! t* = max t  subject to  n_i . x + t <= h_i + d_i  for every face i
//! ```
//!
//! a linear programme in `(x, t)`. Its optimum is at a vertex where four constraints are
//! tight; each 4-subset is solved in floats to pick candidates, and the optimum is then bounded
//! both ways in exact arithmetic (a basis's dual weights shown non-negative by exact signs, its
//! vertex shown feasible; [`largest`]). Deterministic; the cost is `C(m, 4)` subsets times
//! `m` constraint reads for `m` faces, each read one budget unit. There is no cap: the
//! budget decides.
//!
//! Sources: the half-space form is the standard reading of a convex polyhedron (Ziegler,
//! *Lectures on Polytopes*, §1); the largest inscribed ball as an LP is the Chebyshev centre
//! (Boyd and Vandenberghe, *Convex Optimization*, §8.5.1). The pin's offset has no such
//! test: it refuses by fixed caps on how far a face may travel.

use core::cmp::Ordering;
use scx_brep::{Brep, FaceId, FaceSide};

use scx_num::budget::{Budget, Exhausted};
use scx_num::expansion::Expansion;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

/// What the reach found for a convex body of planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Reach {
    /// The offset holds a solid whose largest inscribed ball has this radius (mm).
    Solid {
        /// The radius.
        inner: f64,
    },
    /// The offset leaves no solid at the resolution: the moved half-spaces miss each other by
    /// `short` (mm, at least zero; zero is a set whose largest inscribed ball has a diameter
    /// under the zone, thinner than the resolution at every point). Under half the zone where
    /// the gap is shown under it, at or over it where the walls are shown to cross by the zone.
    Empty {
        /// How far short.
        short: f64,
    },
}

/// The reach of `asks` on `body` when it is one convex solid bounded by planes, else `None`
/// (the reach is not built for it).
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn convex_reach(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<Reach>, Exhausted> {
    let tol = body.resolution().xsect().mm();
    let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(body.faces().len());
    let mut sited: Vec<Sited> = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return Ok(None);
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return Ok(None),
        };
        let d = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| d.mm());
        let h = n.dot(pl.frame().origin().to_vec());
        planes.push((n, h + d));
        sited.push((n, pl.frame().origin().to_vec(), d, 1.0));
        budget.charge(1)?;
    }
    // Convex: every vertex is behind every face's own plane.
    let unmoved: Vec<(Vec3, f64)> = body
        .faces()
        .zip(&planes)
        .map(|(face, &(n, _))| {
            let Surface::Plane(pl) = face.surface() else {
                unreachable!("every face was read as a plane above")
            };
            (n, n.dot(pl.frame().origin().to_vec()))
        })
        .collect();
    for v in body.vertices() {
        for &(n, h) in &unmoved {
            budget.charge(1)?;
            if n.dot(v.point().to_vec()) > h + tol {
                return Ok(None);
            }
        }
    }
    // One measure for "thinner than the resolution" (the coordinator's 12-12 ruling, row
    // PF3362): the cavity's full signed thickness, the inscribed ball's diameter `2 t`. The
    // programme is solved about the body's own centre and its optimum bounded both ways in
    // exact arithmetic ([`largest`], zzJX 1, zzKK), so a body far from the origin reads as it
    // does at it; each band is read only where both bounds fall in it, each compared with the
    // band's edge exactly: at or above the zone a solid; under it either way gone (`short`
    // under half the zone); at or past `-zone` the walls cross (`short` the most they may
    // overshoot, so the room it gives is short of the meeting, never past it). Bounds across a
    // band's edge decide nothing (`None`): the caller keeps a named refusal.
    let half = body.resolution().zone().mm() * 0.5;
    Ok(largest(&local(body, &sited), budget)?.and_then(|o| band(&o, half)))
}

/// The band an optimum of the inscribed ball's programme lies in, `half` half the zone
/// ([`convex_reach`]); `None` where its bounds lie across a band's edge.
fn band(o: &Optimum, half: f64) -> Option<Reach> {
    let (lo, hi) = (&o.lo, o.hi.as_ref());
    let hi_is = |edge: f64, fits: &[Ordering]| hi.is_some_and(|h| fits.contains(&h.cmp_to(edge)));
    if lo.cmp_to(half) != Ordering::Less {
        Some(Reach::Solid { inner: lo.down() })
    } else if hi_is(half, &[Ordering::Less]) && lo.cmp_to(-half) == Ordering::Greater {
        // the band is decided exactly; its double is held under half the zone so that
        // every reader of `short` reads the same band (zzKK 2a: `-Z/2 + d/2` read as
        // `-Z/2` crossed the edge)
        Some(Reach::Empty {
            short: (-lo.down()).clamp(0.0, half.next_down()),
        })
    } else if hi_is(-half, &[Ordering::Less, Ordering::Equal]) {
        Some(Reach::Empty { short: -lo.down() })
    } else {
        None
    }
}

/// What half-spaces have in common ([`common`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Common {
    /// A part the resolution knows: a ball as wide as the zone fits in it.
    Part,
    /// None, or one thinner than the resolution at every point.
    Nothing {
        /// At least the radius of the largest ball in it, zero where they meet in no volume.
        inner: f64,
    },
}

/// What the half-spaces `n . x <= n . q + d` of `sides` have in common within `far` of the centre
/// of `pts` along each axis, decided by bounds on the largest ball in it, both exact
/// ([`largest`], [`band`]); `None` where they do not decide it. Read about that centre, so a set far
/// from the origin reads as one at it. `pts` lie in the half-spaces with every `d` zero.
///
/// The sides are taken one at a time, each the one the ball so far passes farthest, so the cost goes by
/// the few sides that matter, not by the fourth power of a hole's walls. An upper bound from some of them
/// holds for all, so it shows [`Common::Nothing`]; a lower bound does not. [`Common::Part`] is only said of
/// one point that clears every side, taken or left, by half the zone, each read exactly; where the point
/// found does not, the side it clears least is taken too and the search goes on. What rounding may do to
/// the ball grows with `far`: it chooses sides and points, and decides nothing.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn common(
    pts: &[Vec3],
    sides: &[(Vec3, Vec3, f64)],
    far: f64,
    zone: f64,
    budget: &mut Budget,
) -> Result<Option<Common>, Exhausted> {
    let moving: Vec<Sited> = sides.iter().map(|&(n, q, d)| (n, q, d, 1.0)).collect();
    let mut left = about(pts, &moving).rows;
    let mut prog = Local {
        rows: [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .flat_map(|n| [n, -n])
            .map(|n| Plane::new(n, Expansion::of(far), 0.0))
            .collect(),
        spread: far,
    };
    let half = 0.5 * zone;
    // Sides that touch one ball, as a round row of walls does, are not told apart by rounding.
    let slack = 1e-12 * (1.0 + far);
    // The ball so far: at first the centre alone.
    let (mut at, mut radius) = (Vec3::ZERO, f64::INFINITY);
    loop {
        budget.charge(left.len() as u64 + 1)?;
        let room = |r: &Plane| r.h - r.n.dot(at);
        let next = left
            .iter()
            .enumerate()
            .map(|(i, r)| (i, room(r)))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        match next {
            // A ball far over the zone, clear of the sides taken and of those left.
            Some((_, least))
                if least.min(radius) > zone
                    && prog
                        .rows
                        .iter()
                        .filter(|r| r.moves())
                        .chain(&left)
                        .all(|r| r.residual(at).sub(&Expansion::of(half)).sign() >= 0) =>
            {
                return Ok(Some(Common::Part));
            }
            Some((i, least)) if least < radius - slack => prog.rows.push(left.swap_remove(i)),
            _ => {
                let Some((o, spot)) = largest_at(&prog, budget)? else {
                    return Ok(None);
                };
                match band(&o, half) {
                    None => return Ok(None),
                    Some(Reach::Empty { .. }) => {
                        return Ok(o.hi.map(|hi| Common::Nothing {
                            inner: hi.up().max(0.0),
                        }));
                    }
                    Some(Reach::Solid { .. }) => {}
                }
                // The point clears the sides taken by half the zone; the others are asked too.
                budget.charge(left.len() as u64)?;
                let least = left
                    .iter()
                    .enumerate()
                    .map(|(i, r)| (i, spot.room(r)))
                    .reduce(|a, b| if b.1.under(&a.1) { b } else { a });
                match least {
                    Some((i, room)) if room.cmp_to(half) == Ordering::Less => {
                        prog.rows.push(left.swap_remove(i));
                    }
                    _ => return Ok(Some(Common::Part)),
                }
            }
        }
        // Nothing in some of them is nothing in all.
        if upper(&prog, budget)?.is_some_and(|hi| hi.cmp_to(0.0) != Ordering::Greater) {
            return Ok(Some(Common::Nothing { inner: 0.0 }));
        }
        let Some(ball) = ball(&prog, budget)? else {
            return Ok(None);
        };
        let inside = |x: f64| x.clamp(-far, far);
        (at, radius) = (
            Vec3::new(inside(ball.0.x), inside(ball.0.y), inside(ball.0.z)),
            ball.1,
        );
    }
}

/// The largest ball in `prog` in floats: its centre and radius. A choice among candidates, not a bound.
fn ball(prog: &Local, budget: &mut Budget) -> Result<Option<(Vec3, f64)>, Exhausted> {
    let mut best: Option<(Vec3, f64)> = None;
    for (i, a) in prog.rows.iter().enumerate() {
        for (j, b) in prog.rows.iter().enumerate().skip(i + 1) {
            for (k, c) in prog.rows.iter().enumerate().skip(j + 1) {
                for d in prog.rows.iter().skip(k + 1) {
                    budget.charge(prog.rows.len() as u64)?;
                    if let Some((p, _)) = solve4([a, b, c, d].map(Plane::row))
                        && let Some(r) = reads(prog, p)
                        && best.is_none_or(|(_, most)| r > most)
                    {
                        best = Some((p, r));
                    }
                }
            }
        }
    }
    Ok(best)
}

/// A side of a body of planes: its outward unit normal, a point on it, and the body's faces
/// on it.
pub(crate) type PlaneSide = (Vec3, Vec3, Vec<FaceId>);

/// A body of planes that is no convex solid, read as the union of convex pieces (the kept
/// terms of its faces' sides, `crate::terms::plane_pieces`).
#[derive(Debug, Clone)]
pub(crate) struct Pieces {
    /// Every side, each once.
    pub(crate) sides: Vec<PlaneSide>,
    /// Each piece's sides, by index.
    pub(crate) terms: Vec<Vec<usize>>,
    /// The concave side pairs, by index: each piece keeps one side of a pair (or drops both
    /// where another pair drops the other).
    pub(crate) pairs: Vec<(usize, usize)>,
}

/// How far each side moves away from the material under `asks`: the ask of its faces, zero
/// where none is asked (an open face stays); `None` where its faces' asks differ.
fn side_moves(sides: &[PlaneSide], asks: &[(FaceId, Length)]) -> Option<Vec<f64>> {
    sides
        .iter()
        .map(|(_, _, faces)| {
            let mut d: Option<f64> = None;
            for f in faces {
                let at = asks
                    .iter()
                    .find(|(g, _)| g == f)
                    .map_or(0.0, |(_, d)| d.mm());
                match d {
                    Some(e) if e != at => return None,
                    _ => d = Some(at),
                }
            }
            Some(d.unwrap_or(0.0))
        })
        .collect()
}

/// The reach of `asks` on `body` read as the union of its convex `pieces` (row PF6299): its
/// extended offset is the union of the pieces' own (each piece's sides moved), so it holds a
/// solid where one piece's offset does (the largest of their balls, a witness). A ball may
/// straddle two pieces at an elbow, so the pieces' own balls only bound the union's from
/// below (zzRN): it is shown empty only
/// - where every piece's radius is shown not positive (a finite union of sets with no
///   positive ball has none): then the walls' crossing is read as the least overshoot of the
///   pieces (the last piece to close), as [`convex_reach`] reads one body;
/// - where some piece keeps a remnant (a lower bound shown above minus half the zone, zzRP
///   2, [`decide`]), when an upper bound on the union's ball covering the elbows
///   ([`elbow_bound`]) is under half the zone: gone (`short` zero).
///
/// Each piece is read as [`convex_reach`] reads a convex body, about `body`'s centre, its
/// bounds kept through the decision. `None` where neither shows it (a remnant whose bound
/// is not under half the zone, bounds across a band's edge, asks that differ on a side).
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn union_reach(
    body: &Brep,
    pieces: &Pieces,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<Reach>, Exhausted> {
    let half = body.resolution().zone().mm() * 0.5;
    let Some(d) = side_moves(&pieces.sides, asks) else {
        return Ok(None);
    };
    let mut optima: Vec<Optimum> = Vec::with_capacity(pieces.terms.len());
    for piece in &pieces.terms {
        let sited: Vec<Sited> = piece
            .iter()
            .filter_map(|&i| {
                let (n, q, _) = pieces.sides.get(i)?;
                Some((*n, *q, *d.get(i)?, 1.0))
            })
            .collect();
        budget.charge(sited.len() as u64)?;
        match largest(&local(body, &sited), budget)? {
            Some(o) => optima.push(o),
            None => return Ok(None),
        }
    }
    match decide(&optima, half) {
        Decided::Read(reach) => Ok(reach),
        Decided::Elbows => {
            let (o, spread) = centre(body);
            Ok(elbow_bound(o, spread, pieces, &d, half, budget)?
                .then_some(Reach::Empty { short: 0.0 }))
        }
    }
}

/// What the pieces' optima decide of their union ([`union_reach`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Decided {
    /// Decided by the pieces alone (`None`: not read).
    Read(Option<Reach>),
    /// A remnant to be bounded across the elbows ([`elbow_bound`]).
    Elbows,
}

/// The decision of the pieces' optima `optima`, `half` half the zone ([`union_reach`]): a
/// piece's solid witness; every piece's radius shown not positive (the band of each, the least
/// overshoot); else a remnant to bound across the elbows, only where some piece's lower bound
/// is shown above `-half` (zzRP 2: an upper bound not shown at or under zero is no positive
/// remnant, and the elbows' upper bound cannot tell a meeting from a deep crossing); else not
/// read.
fn decide(optima: &[Optimum], half: f64) -> Decided {
    // a piece's solid witness
    if let Some(inner) = optima
        .iter()
        .filter(|o| o.lo.cmp_to(half) != Ordering::Less)
        .map(|o| o.lo.down())
        .reduce(f64::max)
    {
        return Decided::Read(Some(Reach::Solid { inner }));
    }
    // every piece's radius shown not positive: no positive ball in the union
    if optima.iter().all(|o| {
        o.hi.as_ref()
            .is_some_and(|h| h.cmp_to(0.0) != Ordering::Greater)
    }) {
        let mut short: Option<f64> = None;
        for o in optima {
            match band(o, half) {
                Some(Reach::Empty { short: s }) => short = Some(short.map_or(s, |m| m.min(s))),
                _ => return Decided::Read(None),
            }
        }
        return Decided::Read(short.map(|short| Reach::Empty { short }));
    }
    // a positive remnant: gone only under an upper bound covering the elbows
    if optima
        .iter()
        .any(|o| o.lo.cmp_to(-half) == Ordering::Greater)
    {
        Decided::Elbows
    } else {
        Decided::Read(None)
    }
}

/// The centre of `body`'s vertices and their radius about it ([`local`]).
fn centre(body: &Brep) -> (Vec3, f64) {
    let pts: Vec<Vec3> = body.vertices().map(|v| v.point().to_vec()).collect();
    #[allow(clippy::cast_precision_loss)]
    let k = pts.len().max(1) as f64;
    let o = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p) * (1.0 / k);
    let spread = pts.iter().map(|&p| (p - o).length()).fold(0.0, f64::max);
    (o, spread)
}

/// A term of a row: `coef (n . x - h)` for the side `(n, q)` moved `d` away from its material
/// (`h = n . q + d`).
type Part = (f64, Vec3, Vec3, f64);

/// The row `sum_k coef_k (n_k . x - h_k) + c t <= 0` about `body`'s centre `o`; `None` where its
/// normal is not exact in doubles (a bound must hold for the row as written).
fn combined(o: Vec3, parts: &[Part], c: f64) -> Option<Plane> {
    let mut n = Vec3::new(0.0, 0.0, 0.0);
    let mut exact = Expansion::of(0.0);
    for &(k, m, q, d) in parts {
        n += m * k;
        let h = [(m.x, q.x, o.x), (m.y, q.y, o.y), (m.z, q.z, o.z)]
            .iter()
            .fold(Expansion::of(d), |acc, &(nk, qk, ok)| {
                acc.add(&Expansion::of(nk).mul(&Expansion::difference(qk, ok)))
            });
        exact = exact.add(&Expansion::of(k).mul(&h));
    }
    for (sum, pick) in [
        (n.x, (|v: Vec3| v.x) as fn(Vec3) -> f64),
        (n.y, |v: Vec3| v.y),
        (n.z, |v: Vec3| v.z),
    ] {
        let parts_sum = parts.iter().fold(Expansion::of(0.0), |acc, &(k, m, _, _)| {
            acc.add(&Expansion::of(k).mul(&Expansion::of(pick(m))))
        });
        if parts_sum.sub(&Expansion::of(sum)).sign() != 0 {
            return None;
        }
    }
    Some(Plane::new(n, exact, c))
}

/// The programme of `rows` about `o` (`spread` the body's radius there): with `depth`, the
/// depth of the region of centres (its rows each with the variable's share one, the radius's
/// rows left out), else the radius's. A row whose normal cancels exactly is a constant: one it
/// holds is left out (zzRP 1: with the depth's share it would read `depth <= 0` everywhere),
/// one it fails makes the case empty ([`Made::Empty`]). [`Made::Inexact`] where a row is not
/// exact.
fn programme(o: Vec3, rows: &Choice, spread: f64, depth: bool) -> Made {
    let mut planes: Vec<Plane> = Vec::with_capacity(rows.len());
    for (parts, c) in rows {
        if depth && *c != 0.0 {
            continue;
        }
        let Some(plane) = combined(o, parts, *c) else {
            return Made::Inexact;
        };
        if *c == 0.0 && plane.n == Vec3::new(0.0, 0.0, 0.0) {
            if plane.exact.sign() < 0 {
                return Made::Empty;
            }
            continue;
        }
        planes.push(if depth {
            Plane::new(plane.n, plane.exact, 1.0)
        } else {
            plane
        });
    }
    Made::Rows(Local {
        rows: planes,
        spread,
    })
}

/// A programme made of a case's rows ([`programme`]).
enum Made {
    /// A row is not exact in doubles.
    Inexact,
    /// A constant row fails: the case holds no centre.
    Empty,
    /// The programme.
    Rows(Local),
}

/// A choice of one bound's case: its rows, each `(parts, c)` for `sum parts + c r <= 0`.
type Choice = Vec<(Vec<Part>, f64)>;

/// Whether an upper bound on the radius of the largest ball in the union of `pieces` (each
/// side moved by `d`) is under `half` (zzRN: a ball may straddle two pieces at an elbow).
///
/// The ball's centre `x` lies in some piece `P` and the ball within every side all pieces
/// keep. It misses every point outside the union, so its radius is at most the distance from
/// `x` to any point shown outside it:
/// - the foot of `x` on a side `a` of `P` that some piece drops, `a` away (the points just
///   past it are outside `P`), where the foot lies in no other piece;
/// - the point of the edge of a concave pair `(a, b)` nearest `x`, `a` kept by `P` and `b`
///   not, their normals at a right angle and `x` inside `b` by `b >= 0`: `sqrt(a^2 + b^2)`
///   away, at most `a + (sqrt 2 - 1) b` where `a >= b` (the chord: exact at `a = b`, the
///   elbow of equal legs, `r = sqrt 2 (w - r)`), the same swapped where `b >= a`; where it
///   lies in no other piece.
///
/// A piece keeping `a` holds no point just past `a`, and one keeping `a` or `b` none just past
/// both (along the sum of their normals), so only pieces dropping them are cases of a point
/// lying in another piece (zzRP 1). Whether a point lies in a piece is a set of linear rows in
/// `x`; a row whose normal cancels is a constant, left out where it holds and making the case
/// empty where it fails ([`programme`]). So each bound splits into
/// cases (the bound holds, or its point lies in one other piece, or for an edge `b <= 0`),
/// which together cover every `x`: the largest ball over every combination of cases, each a
/// linear programme in `(x, r)` bounded by a dual-feasible basis ([`upper`]), bounds the
/// union's. A bound whose rows are not exact in doubles is left out (it only loosens).
/// `false` where some combination's bound is not shown under `half`.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
fn elbow_bound(
    o: Vec3,
    spread: f64,
    pieces: &Pieces,
    d: &[f64],
    half: f64,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let part = |i: usize, coef: f64| -> Option<Part> {
        let (n, q, _) = pieces.sides.get(i)?;
        Some((coef, *n, *q, *d.get(i)?))
    };
    let normal = |i: usize| pieces.sides.get(i).map(|s| s.0);
    // `n_s . n_a`, where it is exact in doubles
    let cosine = |s: usize, a: usize| -> Option<f64> {
        let (ns, na) = (normal(s)?, normal(a)?);
        let dot = ns.dot(na);
        let exact = [(ns.x, na.x), (ns.y, na.y), (ns.z, na.z)]
            .iter()
            .fold(Expansion::of(0.0), |acc, &(p, q)| {
                acc.add(&Expansion::of(p).mul(&Expansion::of(q)))
            });
        (exact.sub(&Expansion::of(dot)).sign() == 0).then_some(dot)
    };
    // the rows of `x + sum_k a_k n_k` lying in piece `q` (`a_k` the depth of `x` inside side
    // `k`)
    let inside = |q: &[usize], along: &[usize]| -> Option<Choice> {
        q.iter()
            .map(|&s| {
                let mut parts = vec![part(s, 1.0)?];
                for &a in along {
                    let c = cosine(s, a)?;
                    if c != 0.0 {
                        parts.push(part(a, -c)?);
                    }
                }
                Some((parts, 0.0))
            })
            .collect()
    };
    // the chord's slope, rounded up: a larger slope keeps the bound
    let chord = (2.0_f64.sqrt() - 1.0).next_up();
    let common: Vec<usize> = (0..pieces.sides.len())
        .filter(|i| pieces.terms.iter().all(|p| p.contains(i)))
        .collect();
    for (at, piece) in pieces.terms.iter().enumerate() {
        let others: Vec<&Vec<usize>> = pieces
            .terms
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != at)
            .map(|(_, q)| q)
            .collect();
        // the centre in the piece; the ball within every common side
        let mut base: Choice = Vec::new();
        for &i in piece {
            let Some(p) = part(i, 1.0) else {
                return Ok(false);
            };
            base.push((vec![p], 0.0));
        }
        for &i in &common {
            let Some(p) = part(i, 1.0) else {
                return Ok(false);
            };
            base.push((vec![p], 1.0));
        }
        // a side's foot: the bound, or the foot in another piece
        let foot = |a: usize| -> Option<Vec<Choice>> {
            let mut cases = vec![vec![(vec![part(a, 1.0)?], 1.0)]];
            // a piece keeping `a` holds no point past it (zzRP 1)
            for q in others.iter().filter(|q| !q.contains(&a)) {
                cases.push(inside(q, &[a])?);
            }
            Some(cases)
        };
        // a concave pair's edge
        let edge = |a: usize, b: usize| -> Option<Vec<Choice>> {
            let pb = (vec![part(b, 1.0)?], 0.0);
            let mut cases = vec![
                // past `b`: no edge point
                vec![(vec![part(b, -1.0)?], 0.0)],
                // `a >= b >= 0`: `r <= a + chord b`
                vec![
                    pb.clone(),
                    (vec![part(a, 1.0)?, part(b, -1.0)?], 0.0),
                    (vec![part(a, 1.0)?, part(b, chord)?], 1.0),
                ],
                // `b >= a >= 0`: `r <= b + chord a`
                vec![
                    pb.clone(),
                    (vec![part(b, 1.0)?, part(a, -1.0)?], 0.0),
                    (vec![part(b, 1.0)?, part(a, chord)?], 1.0),
                ],
            ];
            // a piece keeping `a` or `b` holds no point past both (zzRP 1)
            for q in others.iter().filter(|q| !q.contains(&a) && !q.contains(&b)) {
                let mut case = inside(q, &[a, b])?;
                case.push(pb.clone());
                cases.push(case);
            }
            Some(cases)
        };
        // each bound's cases, `None` where one is not exact (the bound left out)
        let mut bounds: Vec<Vec<Choice>> = Vec::new();
        for &a in piece.iter().filter(|a| !common.contains(a)) {
            bounds.extend(foot(a));
        }
        for &(p, q) in &pieces.pairs {
            let (a, b) = match (piece.contains(&p), piece.contains(&q)) {
                (true, false) => (p, q),
                (false, true) => (q, p),
                _ => continue,
            };
            if cosine(a, b) != Some(0.0) {
                continue;
            }
            bounds.extend(edge(a, b));
        }
        let Some(combinations) = bounds
            .iter()
            .try_fold(1_usize, |n, b| n.checked_mul(b.len()))
        else {
            return Ok(false);
        };
        for mut pick in 0..combinations {
            let mut rows = base.clone();
            for cases in &bounds {
                if let Some(case) = cases.get(pick % cases.len()) {
                    rows.extend(case.iter().cloned());
                }
                pick /= cases.len();
            }
            // a case with a constant row it fails holds no centre
            let (planes, region) = match (
                programme(o, &rows, spread, false),
                programme(o, &rows, spread, true),
            ) {
                (Made::Rows(p), Made::Rows(r)) => (p, r),
                (Made::Inexact, _) | (_, Made::Inexact) => return Ok(false),
                _ => continue,
            };
            // a combination whose region of centres has no interior is skipped: the
            // regions with one cover every centre but a set of no volume, and the radius is
            // continuous in the centre, so their bounds hold at those centres too
            budget.charge(region.rows.len() as u64)?;
            if upper(&region, budget)?.is_some_and(|depth| depth.cmp_to(0.0) != Ordering::Greater) {
                continue;
            }
            budget.charge(planes.rows.len() as u64)?;
            match upper(&planes, budget)? {
                Some(hi) if hi.cmp_to(half) == Ordering::Less => {}
                _ => return Ok(false),
            }
        }
    }
    Ok(true)
}

/// The wall at which the faces of `asks` on `body`, read as the union of its convex `pieces`,
/// meet ([`meets`] of each piece, the open faces staying): the greatest of the pieces'
/// meetings, the last meeting over the moving supports (row PF6299), and the least, the
/// first. `None` where a piece's is not read, no face moves, or a side's faces' asks differ.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn union_meets(
    body: &Brep,
    pieces: &Pieces,
    asks: &[(FaceId, Length)],
    wall: f64,
    budget: &mut Budget,
) -> Result<Option<(f64, f64)>, Exhausted> {
    if !(wall.is_finite() && wall > 0.0) {
        return Ok(None);
    }
    let Some(d) = side_moves(&pieces.sides, asks) else {
        return Ok(None);
    };
    let mut at: Option<(f64, f64)> = None;
    for piece in &pieces.terms {
        let sited: Vec<Sited> = piece
            .iter()
            .filter_map(|&i| {
                let (n, q, _) = pieces.sides.get(i)?;
                Some((*n, *q, 0.0, -*d.get(i)? / wall))
            })
            .collect();
        if sited.iter().all(|s| s.3 <= 0.0) {
            return Ok(None);
        }
        budget.charge(sited.len() as u64)?;
        let Some(meet) = largest(&local(body, &sited), budget)?
            .filter(|o| o.hi.is_some())
            .map(|o| o.lo.down())
            .filter(|lo| lo.is_finite())
        else {
            return Ok(None);
        };
        at = Some(at.map_or((meet, meet), |(last, first)| {
            (last.max(meet), first.min(meet))
        }));
    }
    Ok(at)
}

/// A face's plane as read: its outward normal `n`, a point `q` on it, the distance `d` it
/// moves away from the material, and its share `c` of the programme's variable.
type Sited = (Vec3, Vec3, f64, f64);

/// The rows `n . x + c t <= h` about the centre `o` of `body`'s vertices,
/// `h = n . (q - o) + d` held exactly ([`Expansion`]), each with the nearest double for the
/// float solve, and the radius about `o` of the vertices: the programme in coordinates local
/// to the body (zzJX 1: a body 500 m from the origin read its planes' offsets to 5e-4 mm in
/// world coordinates), the same programme as the body's exactly, translated by `o`.
fn local(body: &Brep, planes: &[Sited]) -> Local {
    let pts: Vec<Vec3> = body.vertices().map(|v| v.point().to_vec()).collect();
    about(&pts, planes)
}

/// [`local`], about the centre of `pts`.
fn about(pts: &[Vec3], planes: &[Sited]) -> Local {
    #[allow(clippy::cast_precision_loss)]
    let k = pts.len().max(1) as f64;
    let o = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p) * (1.0 / k);
    let spread = pts.iter().map(|&p| (p - o).length()).fold(0.0, f64::max);
    let rows = planes
        .iter()
        .map(|&(n, q, d, c)| {
            let exact = [(n.x, q.x, o.x), (n.y, q.y, o.y), (n.z, q.z, o.z)]
                .iter()
                .fold(Expansion::of(d), |acc, &(nk, qk, ok)| {
                    acc.add(&Expansion::of(nk).mul(&Expansion::difference(qk, ok)))
                });
            Plane::new(n, exact, c)
        })
        .collect();
    Local { rows, spread }
}

/// A row `(n, h, c)` of a programme `n . x + c t <= h`, `h` the double nearest the row's
/// exact offset.
type Row = (Vec3, f64, f64);

/// A row `n . x + c t <= h` of a programme, its offset `h` exactly and the double nearest it.
#[derive(Debug, Clone)]
struct Plane {
    n: Vec3,
    h: f64,
    c: f64,
    exact: Expansion,
}

impl Plane {
    fn new(n: Vec3, exact: Expansion, c: f64) -> Self {
        let h = exact.quotient(&Expansion::of(1.0));
        Plane { n, h, c, exact }
    }

    /// The row in doubles, for the float solve.
    fn row(&self) -> Row {
        (self.n, self.h, self.c)
    }

    /// Whether the row moves (`c` positive) rather than stays (an open face).
    fn moves(&self) -> bool {
        self.c > 0.0
    }

    /// `h - n . p` at the double point `p`, exactly.
    fn residual(&self, p: Vec3) -> Expansion {
        let n = self.n;
        [(n.x, p.x), (n.y, p.y), (n.z, p.z)]
            .iter()
            .fold(self.exact.clone(), |acc, &(a, b)| {
                acc.sub(&Expansion::of(a).mul(&Expansion::of(b)))
            })
    }
}

/// A programme's rows in coordinates local to its body, and the body's radius there.
struct Local {
    rows: Vec<Plane>,
    spread: f64,
}

/// A value `num / den` held exactly, `den` positive.
#[derive(Debug, Clone)]
struct Ratio {
    num: Expansion,
    den: Expansion,
}

impl Ratio {
    /// How the value compares with the double `edge`, exactly.
    fn cmp_to(&self, edge: f64) -> Ordering {
        self.num
            .sub(&self.den.mul(&Expansion::of(edge)))
            .sign()
            .cmp(&0)
    }

    /// Whether the value is under `other`'s, exactly.
    fn under(&self, other: &Ratio) -> bool {
        self.num
            .mul(&other.den)
            .sub(&other.num.mul(&self.den))
            .sign()
            < 0
    }

    /// A double at or under the value (the nearest read, stepped down until it is shown
    /// under exactly), or minus infinity.
    fn down(&self) -> f64 {
        let mut v = self.num.quotient(&self.den);
        for _ in 0..64 {
            if !v.is_finite() {
                break;
            }
            if self.cmp_to(v) != Ordering::Less {
                return v;
            }
            v = v.next_down();
        }
        f64::NEG_INFINITY
    }

    /// A double at or over the value, as [`Ratio::down`] is at or under it, or infinity.
    fn up(&self) -> f64 {
        let mut v = self.num.quotient(&self.den);
        for _ in 0..64 {
            if !v.is_finite() {
                break;
            }
            if self.cmp_to(v) != Ordering::Greater {
                return v;
            }
            v = v.next_up();
        }
        f64::INFINITY
    }
}

/// Bounds on a programme's optimum, each exact: `lo <= max t <= hi`, `hi` open (`None`)
/// where no dual certificate was found ([`largest`]).
#[derive(Debug, Clone)]
struct Optimum {
    lo: Ratio,
    hi: Option<Ratio>,
}

/// The wall at which the faces of `asks` on `body` meet when it is one convex solid bounded
/// by planes, each moved into the material by its ask's share of `wall` (`|d| / wall`, one on
/// an inward shell) and every other face (an open one) left: the largest `s` with a point
/// `x` where `n_i . x + s m_i <= h_i` for every face, `m_i` its share (zzJN Q2: the actual
/// moving supports, so a face that stays slows the meeting, unlike the overshoot `short` of
/// [`Reach::Empty`], which reads the inscribed ball shrinking at unit speed). At that wall the
/// moved half-spaces hold a set of no volume. A linear programme in `(x, s)`, solved as
/// [`convex_reach`]'s about the body's centre; a double at or under the lower bound of its
/// optimum is returned, so the wall named is never past the meeting (zzJX 1); `None` where the
/// body is not such a solid, no face moves, or the bounds are not read.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn meets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    wall: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, Exhausted> {
    if !(wall.is_finite() && wall > 0.0) {
        return Ok(None);
    }
    let tol = body.resolution().xsect().mm();
    let mut rows: Vec<(Vec3, f64, f64)> = Vec::with_capacity(body.faces().len());
    let mut sited: Vec<Sited> = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return Ok(None);
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return Ok(None),
        };
        let share = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| -d.mm() / wall);
        rows.push((n, n.dot(pl.frame().origin().to_vec()), share));
        sited.push((n, pl.frame().origin().to_vec(), 0.0, share));
        budget.charge(1)?;
    }
    if rows.iter().all(|r| r.2 <= 0.0) {
        return Ok(None);
    }
    // Convex: every vertex is behind every face's own plane (as [`convex_reach`]).
    for v in body.vertices() {
        for &(n, h, _) in &rows {
            budget.charge(1)?;
            if n.dot(v.point().to_vec()) > h + tol {
                return Ok(None);
            }
        }
    }
    Ok(largest(&local(body, &sited), budget)?
        .filter(|o| o.hi.is_some())
        .map(|o| o.lo.down())
        .filter(|lo| lo.is_finite()))
}

/// Exact bounds on `max t` subject to `n . x + c t <= h` for each row (`c` zero or positive),
/// or `None` when no point is shown feasible (zzJX 1, zzKK).
///
/// Every 4-subset of rows is solved in floats (Cramer) for its vertex `(p, t)`: that picks the
/// candidates; nothing read in floats is a bound.
///
/// **A basis.** The rows' matrix `A` (rows `(n, c)`, doubles) has its cofactors and
/// determinant computed exactly ([`Expansion`]). Its dual weights `y = A^-T e_4` (so
/// `sum y (n, c) = (0, 0, 0, 1)` exactly) are shown non-negative by the exact signs of their
/// numerators and the determinant; then for every feasible `(x, t)`,
/// `t = sum y (n . x + c t) <= sum y h`: an upper bound with no bound on `x` needed, the exact
/// quotient `sum y h` held as a [`Ratio`] (zzKK 1). If the vertex itself (exact, by Cramer)
/// satisfies every row exactly, it is feasible and the two bounds are one: the optimum exactly.
/// Candidates whose float weights are not below `-1e-9` are tried in order of their float `t`.
///
/// **Otherwise the lower bound** is the float vertex with the greatest float bound, read
/// exactly: a fixed row (`c` zero, an open face) it does not satisfy exactly moves it toward
/// the centre, inside every face of the body, by the least share that is then shown to (zzKK
/// 2b: a point outside a fixed plane is no witness); the bound is the least `(h - n . p) / c`
/// over the moving rows, each exact.
fn largest(prog: &Local, budget: &mut Budget) -> Result<Option<Optimum>, Exhausted> {
    Ok(largest_at(prog, budget)?.map(|(o, _)| o))
}

/// [`largest`], with a point that holds its lower bound.
fn largest_at(prog: &Local, budget: &mut Budget) -> Result<Option<(Optimum, Spot)>, Exhausted> {
    let planes = &prog.rows;
    let m = planes.len() as u64;
    // the float vertex with the greatest float bound, and the dual-feasible candidates
    let mut best: Option<(Vec3, f64)> = None;
    let mut duals: Vec<([&Plane; 4], f64)> = Vec::new();
    for (i, a) in planes.iter().enumerate() {
        for (j, b) in planes.iter().enumerate().skip(i + 1) {
            for (k, c) in planes.iter().enumerate().skip(j + 1) {
                for d in planes.iter().skip(k + 1) {
                    budget.charge(m)?;
                    let four = [a, b, c, d];
                    let rows = four.map(Plane::row);
                    let Some((p, t)) = solve4(rows) else {
                        continue;
                    };
                    if let Some(lower) = reads(prog, p)
                        && best.is_none_or(|(_, b)| lower > b)
                    {
                        best = Some((p, lower));
                    }
                    if t.is_finite() && dual(rows).is_some() {
                        duals.push((four, t));
                    }
                }
            }
        }
    }
    duals.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut hi: Option<(Ratio, f64)> = None;
    for &(four, t) in &duals {
        // past the least certified bound by more than its float reading's error: none better
        if let Some(&(_, at)) = hi.as_ref()
            && t > at + 1e-9 * (1.0 + prog.spread + at.abs())
        {
            break;
        }
        budget.charge(m)?;
        let Some((value, vertex)) = basis(four) else {
            continue;
        };
        if feasible(prog, &vertex) {
            let Vertex {
                coords: [x, y, z, _],
                den,
            } = vertex;
            let o = Optimum {
                lo: value.clone(),
                hi: Some(value),
            };
            return Ok(Some((
                o,
                Spot {
                    coords: [x, y, z],
                    den,
                },
            )));
        }
        if hi.as_ref().is_none_or(|(h, _)| value.under(h)) {
            hi = Some((value, t));
        }
    }
    let lo = best.and_then(|(p, _)| witness(prog, p));
    Ok(lo.map(|(lo, p)| {
        let o = Optimum {
            lo,
            hi: hi.map(|(h, _)| h),
        };
        let spot = Spot {
            coords: [p.x, p.y, p.z].map(Expansion::of),
            den: Expansion::of(1.0),
        };
        (o, spot)
    }))
}

/// The least upper bound on `max t` shown by a dual-feasible basis of `prog` ([`largest`]'s
/// bases, without its feasible witness), or `None` where no basis shows one.
fn upper(prog: &Local, budget: &mut Budget) -> Result<Option<Ratio>, Exhausted> {
    let planes = &prog.rows;
    let m = planes.len() as u64;
    let mut duals: Vec<([&Plane; 4], f64)> = Vec::new();
    for (i, a) in planes.iter().enumerate() {
        for (j, b) in planes.iter().enumerate().skip(i + 1) {
            for (k, c) in planes.iter().enumerate().skip(j + 1) {
                for d in planes.iter().skip(k + 1) {
                    budget.charge(m)?;
                    let four = [a, b, c, d];
                    let rows = four.map(Plane::row);
                    let Some((_, t)) = solve4(rows) else {
                        continue;
                    };
                    if t.is_finite() && dual(rows).is_some() {
                        duals.push((four, t));
                    }
                }
            }
        }
    }
    duals.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut hi: Option<(Ratio, f64)> = None;
    for &(four, t) in &duals {
        if let Some(&(_, at)) = hi.as_ref()
            && t > at + 1e-9 * (1.0 + prog.spread + at.abs())
        {
            break;
        }
        budget.charge(m)?;
        let Some((value, _)) = basis(four) else {
            continue;
        };
        if hi.as_ref().is_none_or(|(h, _)| value.under(h)) {
            hi = Some((value, t));
        }
    }
    Ok(hi.map(|(h, _)| h))
}

/// The float bound the point `p` holds: the least `(h - n . p) / c` over the moving rows, or
/// `None` where a fixed row misses it by more than a millionth of a millionth of the body's
/// size or no row moves. A choice among candidates, not a bound.
fn reads(prog: &Local, p: Vec3) -> Option<f64> {
    let slack = 1e-12 * (1.0 + prog.spread);
    let mut lower = f64::INFINITY;
    for row in &prog.rows {
        let (n, h, c) = row.row();
        let r = h - n.dot(p);
        if row.moves() {
            lower = lower.min(r / c);
        } else if r < -slack {
            return None;
        }
    }
    lower.is_finite().then_some(lower)
}

/// An exact lower bound from the float point `p`: moved toward the centre (the origin, inside
/// every face of the body) by the least share shown to satisfy every fixed row exactly, then
/// the least `(h - n . p) / c` over the moving rows, exact, with the point it is read at. `None`
/// where no share up to a millionth is shown, or no row moves.
fn witness(prog: &Local, p: Vec3) -> Option<(Ratio, Vec3)> {
    let holds = |at: Vec3| {
        prog.rows
            .iter()
            .filter(|r| !r.moves())
            .all(|r| r.residual(at).sign() >= 0)
    };
    let mut share = prog
        .rows
        .iter()
        .filter(|r| !r.moves())
        .map(|r| (r.n.dot(p), r.h))
        .filter(|&(a, h)| a > h && h > 0.0)
        .map(|(a, h)| (a - h) / a)
        .fold(0.0_f64, f64::max);
    let mut at = p * (1.0 - share);
    for _ in 0..8 {
        if share > 1e-6 {
            return None;
        }
        at = p * (1.0 - share);
        if holds(at) {
            break;
        }
        share = if share == 0.0 {
            f64::EPSILON
        } else {
            share * 4.0
        };
    }
    if !holds(at) {
        return None;
    }
    prog.rows
        .iter()
        .filter(|r| r.moves())
        .map(|r| Ratio {
            num: r.residual(at),
            den: Expansion::of(r.c),
        })
        .reduce(|a, b| if b.under(&a) { b } else { a })
        .map(|lo| (lo, at))
}

/// A point held exactly: the numerators of its coordinates over a positive common denominator.
struct Spot {
    coords: [Expansion; 3],
    den: Expansion,
}

impl Spot {
    /// `h - n . p` at this point, exactly.
    fn room(&self, r: &Plane) -> Ratio {
        let num = [r.n.x, r.n.y, r.n.z]
            .iter()
            .zip(&self.coords)
            .fold(r.exact.mul(&self.den), |acc, (&a, x)| {
                acc.sub(&x.mul(&Expansion::of(a)))
            });
        Ratio {
            num,
            den: self.den.clone(),
        }
    }
}

/// The vertex `(x, t)` of a basis held exactly: the numerators of its four coordinates over a
/// positive common denominator (Cramer).
struct Vertex {
    coords: [Expansion; 4],
    den: Expansion,
}

/// The basis of rows `four`: where its matrix is not singular and its dual weights are shown
/// non-negative exactly, the upper bound `sum y h` ([`largest`]) and the basis's vertex.
fn basis(four: [&Plane; 4]) -> Option<(Ratio, Vertex)> {
    let a = four.map(|r| [r.n.x, r.n.y, r.n.z, r.c]);
    // the cofactors of the last column: the dual weights' numerators
    let last: [Expansion; 4] = core::array::from_fn(|k| cofactor(&a, k, 3));
    let det = a
        .iter()
        .zip(&last)
        .fold(Expansion::default(), |acc, (row, w)| {
            acc.add(&Expansion::of(row[3]).mul(w))
        });
    let sd = det.sign();
    if sd == 0 || last.iter().any(|w| w.sign() * sd < 0) {
        return None;
    }
    let flip = |e: Expansion| if sd < 0 { e.neg() } else { e };
    let coords: [Expansion; 4] = core::array::from_fn(|j| {
        flip(
            four.iter()
                .enumerate()
                .fold(Expansion::default(), |acc, (k, r)| {
                    acc.add(&r.exact.mul(&cofactor(&a, k, j)))
                }),
        )
    });
    let den = flip(det);
    let [_, _, _, t] = &coords;
    let value = Ratio {
        num: t.clone(),
        den: den.clone(),
    };
    Some((value, Vertex { coords, den }))
}

/// Whether the exact vertex satisfies every row exactly: `n . X + c T <= h D` for the
/// numerators `(X, T)` over the positive denominator `D`.
fn feasible(prog: &Local, v: &Vertex) -> bool {
    prog.rows.iter().all(|r| {
        let lhs = [r.n.x, r.n.y, r.n.z, r.c]
            .iter()
            .zip(&v.coords)
            .fold(Expansion::default(), |acc, (&a, x)| {
                acc.add(&x.mul(&Expansion::of(a)))
            });
        lhs.sub(&r.exact.mul(&v.den)).sign() <= 0
    })
}

/// The cofactor of entry `(k, j)` of the 4 x 4 matrix `a` of doubles, exactly.
fn cofactor(a: &[[f64; 4]; 4], k: usize, j: usize) -> Expansion {
    let drop = |[a0, a1, a2, a3]: [f64; 4]| match j {
        0 => [a1, a2, a3],
        1 => [a0, a2, a3],
        2 => [a0, a1, a3],
        _ => [a0, a1, a2],
    };
    let [r0, r1, r2, r3] = *a;
    let [m0, m1, m2] = match k {
        0 => [r1, r2, r3],
        1 => [r0, r2, r3],
        2 => [r0, r1, r3],
        _ => [r0, r1, r2],
    }
    .map(drop);
    let x = Expansion::of;
    let prod = |p: f64, q: f64, r: f64| x(p).mul(&x(q)).mul(&x(r));
    let minor = prod(m0[0], m1[1], m2[2])
        .add(&prod(m0[1], m1[2], m2[0]))
        .add(&prod(m0[2], m1[0], m2[1]))
        .sub(&prod(m0[2], m1[1], m2[0]))
        .sub(&prod(m0[0], m1[2], m2[1]))
        .sub(&prod(m0[1], m1[0], m2[2]));
    if (k + j).is_multiple_of(2) {
        minor
    } else {
        minor.neg()
    }
}

/// The multipliers `y` of four rows with `sum y_k (n_k, c_k) = (0, 0, 0, 1)` (Cramer on the
/// transposed system), clamped at zero, or `None` where the rows are singular or a multiplier
/// is below `-1e-9` (the vertex is not shown optimal).
fn dual(rows: [(Vec3, f64, f64); 4]) -> Option<[f64; 4]> {
    let cols = rows.map(|(n, _, c)| [n.x, n.y, n.z, c]);
    let det = det4(cols[0], cols[1], cols[2], cols[3]);
    if det.abs() < 1e-12 {
        return None;
    }
    let e = [0.0, 0.0, 0.0, 1.0];
    let y = [
        det4(e, cols[1], cols[2], cols[3]) / det,
        det4(cols[0], e, cols[2], cols[3]) / det,
        det4(cols[0], cols[1], e, cols[3]) / det,
        det4(cols[0], cols[1], cols[2], e) / det,
    ];
    if y.iter().any(|&v| v.is_nan() || v < -1e-9) {
        return None;
    }
    Some(y.map(|v| v.max(0.0)))
}

/// The solution `(x, t)` of `n_k . x + c_k t = h_k` for four rows by Cramer's rule, or
/// `None` when they are singular (the rows' normals are unit and `c_k` at most one, so the
/// determinant is on the scale of one).
fn solve4(rows: [(Vec3, f64, f64); 4]) -> Option<(Vec3, f64)> {
    let cx = rows.map(|r| r.0.x);
    let cy = rows.map(|r| r.0.y);
    let cz = rows.map(|r| r.0.z);
    let c1 = rows.map(|r| r.2);
    let ch = rows.map(|r| r.1);
    let det = det4(cx, cy, cz, c1);
    if det.abs() < 1e-12 {
        return None;
    }
    let p = Vec3::new(
        det4(ch, cy, cz, c1) / det,
        det4(cx, ch, cz, c1) / det,
        det4(cx, cy, ch, c1) / det,
    );
    Some((p, det4(cx, cy, cz, ch) / det))
}

/// The determinant of the 4 x 4 matrix with these columns, by its first column's cofactors.
fn det4(a: [f64; 4], b: [f64; 4], c: [f64; 4], d: [f64; 4]) -> f64 {
    // Each column without row 0, 1, 2, 3 in turn.
    let drop = |x: [f64; 4]| {
        [
            [x[1], x[2], x[3]],
            [x[0], x[2], x[3]],
            [x[0], x[1], x[3]],
            [x[0], x[1], x[2]],
        ]
    };
    let det3 = |b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
        b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0])
            + b[2] * (c[0] * d[1] - c[1] * d[0])
    };
    let ([b0, b1, b2, b3], [c0, c1, c2, c3], [d0, d1, d2, d3]) = (drop(b), drop(c), drop(d));
    a[0] * det3(b0, c0, d0) - a[1] * det3(b1, c1, d1) + a[2] * det3(b2, c2, d2)
        - a[3] * det3(b3, c3, d3)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The walls of a prism with `k` sides round the point `o`, 10 from its axis and 10 either way along
    /// it, each in by `d`.
    fn prism(k: usize, o: Vec3, d: f64) -> (Vec<Vec3>, Vec<(Vec3, Vec3, f64)>) {
        let (mut pts, mut sides) = (Vec::new(), Vec::new());
        for i in 0..k {
            let a = core::f64::consts::TAU * i as f64 / k as f64;
            let n = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0);
            sides.push((n, o + n * 10.0, -d));
            pts.push(o + n * 10.0 + Vec3::Z * 10.0);
            pts.push(o + n * 10.0 - Vec3::Z * 10.0);
        }
        (pts, sides)
    }

    /// 60 walls in by 10 meet on the axis: nothing is left past it, a part under the zone 1e-6 short of it
    /// and one the zone knows 1e-4 short, at the origin and 200 m away, on a budget the walls four at a time
    /// would pass 50 times over.
    #[test]
    fn many_walls_are_read_by_the_few_that_matter() {
        for o in [Vec3::ZERO, Vec3::new(2e5, -1e5, 3e4)] {
            for (short, thin) in [
                (-1.0, Some(0.0)),
                (1e-6, Some(1e-6)),
                (1e-4, None),
                (5.0, None),
            ] {
                let (pts, sides) = prism(60, o, 10.0 - short);
                let mut budget = Budget::new(600_000);
                let got = common(&pts, &sides, 100.0, 1e-5, &mut budget).unwrap();
                match (got, thin) {
                    (Some(Common::Part), None) => {}
                    (Some(Common::Nothing { inner }), Some(r)) => {
                        // The walls' places are doubles 2e5 from the origin.
                        assert!((inner - r).abs() < 1e-9, "{o:?} {short}: {inner}");
                    }
                    other => panic!("{o:?} {short}: {other:?}"),
                }
            }
        }
    }

    /// A square prism 6 x 6 x 30 with two walls in by 2.999998 is 4e-6 wide there, and nothing. A plane
    /// that stands and cuts a corner off, `0.6 x + 0.8 y <= 3.4`, is 1 clear of the middle and brings
    /// nothing back, whichever side comes first (review 1321G).
    #[test]
    fn a_side_clear_of_the_part_undoes_no_closure() {
        let walls = |x: f64| {
            vec![
                (Vec3::X, Vec3::X * 3.0, -x),
                (-Vec3::X, Vec3::X * -3.0, -x),
                (Vec3::Y, Vec3::Y * 3.0, 0.0),
                (-Vec3::Y, Vec3::Y * -3.0, 0.0),
            ]
        };
        let square = [(3.0, 3.0), (-3.0, 3.0), (-3.0, -3.0), (3.0, -3.0)];
        let cut = [
            (3.0, 2.0),
            (5.0 / 3.0, 3.0),
            (-3.0, 3.0),
            (-3.0, -3.0),
            (3.0, -3.0),
        ];
        for (x, thin) in [(2.999998, true), (2.9, false)] {
            for (corners, clip) in [(&square[..], false), (&cut[..], true)] {
                let pts: Vec<Vec3> = corners
                    .iter()
                    .flat_map(|&(x, y)| [15.0, -15.0].map(|z| Vec3::new(x, y, z)))
                    .collect();
                let mut sides = walls(x);
                if clip {
                    sides.push((Vec3::new(0.6, 0.8, 0.0), Vec3::new(3.0, 2.0, 0.0), 0.0));
                }
                for _ in 0..sides.len() {
                    sides.rotate_left(1);
                    let got = common(&pts, &sides, 400.0, 1e-5, &mut Budget::unlimited()).unwrap();
                    match got {
                        Some(Common::Part) => assert!(!thin, "clip {clip}, in by {x}"),
                        Some(Common::Nothing { inner }) => {
                            assert!(thin && (inner - 2e-6).abs() < 1e-11, "clip {clip}: {inner}");
                        }
                        None => panic!("clip {clip}, in by {x}: not decided"),
                    }
                }
            }
        }
    }

    /// The clipped prism above with each wall in to about `a = 5e-6`, half the zone, of its axis, and `x`
    /// across a quarter of `d` under the zone. The first three walls taken leave a ball a hair over half the
    /// zone, and the fourth cuts it by less than rounding may do in a large body: it is nothing all the same,
    /// and the answer is the planes', however far the body reaches (review 1325U). As much over the zone
    /// both ways across, it is a part.
    #[test]
    fn a_wall_a_hair_inside_the_ball_still_counts() {
        let corners = [
            (3.0, 2.0),
            (5.0 / 3.0, 3.0),
            (-3.0, 3.0),
            (-3.0, -3.0),
            (3.0, -3.0),
        ];
        let pts: Vec<Vec3> = corners
            .iter()
            .flat_map(|&(x, y)| [15.0, -15.0].map(|z| Vec3::new(x, y, z)))
            .collect();
        let a = 5e-6;
        for d in [1e-10, 1e-6] {
            for open in [false, true] {
                let (x, y) = if open { (0.25, 0.25) } else { (-0.25, 0.0) };
                let mut sides = vec![
                    (Vec3::X, Vec3::X * 3.0, -3.0 + (a - d) + x * d),
                    (-Vec3::X, Vec3::X * -3.0, -3.0 + (a + d)),
                    (Vec3::Y, Vec3::Y * 3.0, -3.0 + (a - d) + y * d),
                    (-Vec3::Y, Vec3::Y * -3.0, -3.0 + (a + d)),
                    (
                        Vec3::new(0.6, 0.8, 0.0),
                        Vec3::new(3.0, 2.0, 0.0),
                        -3.4 + (a - d),
                    ),
                ];
                for far in [400.0, 8e6] {
                    for _ in 0..sides.len() {
                        let got =
                            common(&pts, &sides, far, 1e-5, &mut Budget::unlimited()).unwrap();
                        match got {
                            Some(Common::Part) => assert!(open, "d {d}, far {far}"),
                            Some(Common::Nothing { inner }) => assert!(
                                !open && (inner - (a - 0.125 * d)).abs() < 1e-14,
                                "d {d}, far {far}, open {open}: {inner}"
                            ),
                            None => panic!("d {d}, far {far}, open {open}: not decided"),
                        }
                        sides.rotate_left(1);
                    }
                }
            }
        }
    }

    /// The programme of these rows `(n, h, c)`, in local coordinates already.
    fn programme(rows: &[(Vec3, f64, f64)], spread: f64) -> Local {
        Local {
            rows: rows
                .iter()
                .map(|&(n, h, c)| Plane::new(n, Expansion::of(h), c))
                .collect(),
            spread,
        }
    }

    fn solve(prog: &Local) -> Optimum {
        let mut budget = Budget::new(1 << 30);
        largest(prog, &mut budget)
            .unwrap()
            .expect("a feasible point")
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// zzKK 2b: moving rows `-x + t <= 2`, `-y + t <= 3`, `+-z + t <= 10` and fixed rows
    /// `x <= 2` and `(x + y) / sqrt 2 <= (3 + 2 delta) / sqrt 2`, `delta = 2^-38`: the first
    /// and the fixed `x` rows give `t <= 4`, held at `(2, 1, 0)`. Both bounds are exactly 4,
    /// and a point outside the fixed `x` plane is no witness past it.
    #[test]
    fn a_fixed_row_bounds_the_optimum_exactly() {
        let delta = scx_num::fmath::powi(2.0, -38);
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let prog = programme(
            &[
                (v(-1.0, 0.0, 0.0), 2.0, 1.0),
                (v(0.0, -1.0, 0.0), 3.0, 1.0),
                (v(0.0, 0.0, 1.0), 10.0, 1.0),
                (v(0.0, 0.0, -1.0), 10.0, 1.0),
                (v(1.0, 0.0, 0.0), 2.0, 0.0),
                (v(s, s, 0.0), (3.0 + 2.0 * delta) * s, 0.0),
            ],
            12.0,
        );
        let o = solve(&prog);
        assert_eq!(o.lo.cmp_to(4.0), Ordering::Equal, "{o:?}");
        assert_eq!(o.hi.unwrap().cmp_to(4.0), Ordering::Equal);
        for out in [1e-12, 1e-9] {
            let (lo, _) = witness(&prog, v(2.0 + out, 1.0, 0.0)).expect("moved inside");
            assert_ne!(lo.cmp_to(4.0), Ordering::Greater, "{out}: {}", lo.down());
            assert!(lo.down() > 4.0 - 1e-6, "{out}: {}", lo.down());
        }
    }

    /// A fixed diagonal row tight at the optimum: `t = (H / s + 5) / 2` exactly, `s` the
    /// diagonal's double; a point just outside the diagonal is moved inside before it bounds.
    #[test]
    fn a_tight_diagonal_is_held_exactly() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let big_h = 4.0;
        let prog = programme(
            &[
                (v(-1.0, 0.0, 0.0), 2.0, 1.0),
                (v(0.0, -1.0, 0.0), 3.0, 1.0),
                (v(0.0, 0.0, 1.0), 10.0, 1.0),
                (v(0.0, 0.0, -1.0), 10.0, 1.0),
                (v(s, s, 0.0), big_h, 0.0),
            ],
            12.0,
        );
        // t* = (H + 5 s) / (2 s)
        let exact = Ratio {
            num: Expansion::of(big_h).add(&Expansion::of(5.0).mul(&Expansion::of(s))),
            den: Expansion::of(2.0).mul(&Expansion::of(s)),
        };
        let o = solve(&prog);
        assert!(
            !exact.under(&o.lo) && !o.hi.as_ref().unwrap().under(&exact),
            "{o:?}"
        );
        let t = o.lo.down();
        let p = v(t - 2.0, t - 3.0, 0.0) * (1.0 + 1e-13);
        assert!(s * p.x + s * p.y > big_h, "the probe is outside");
        let (lo, _) = witness(&prog, p).expect("moved inside");
        assert!(!exact.under(&lo), "{}", lo.down());
    }

    /// zzKK 1: three nearly dependent normals (equatorial, 120 degrees apart, each with the
    /// same `1e-9` up, normalized) over a floor: the upper bound needs no bound on the point
    /// (the dual weights are exact), and both bounds are the floor's `1 / (1 + b)`.
    #[test]
    fn nearly_dependent_normals_bound_the_optimum() {
        let b = 1e-9;
        let rows: Vec<(Vec3, f64, f64)> = (0..3)
            .map(|i| {
                let a = f64::from(i) * 2.0 * core::f64::consts::PI / 3.0;
                let n = v(scx_num::fmath::cos(a), scx_num::fmath::sin(a), b);
                (n * (1.0 / n.length()), 1.0, 1.0)
            })
            .chain([(v(0.0, 0.0, -1.0), 0.0, 1.0)])
            .collect();
        let o = solve(&programme(&rows, 2.0));
        let hi = o.hi.as_ref().expect("a certified upper bound");
        assert!(!hi.under(&o.lo));
        let want = 1.0 / (1.0 + b);
        assert!((o.lo.down() - want).abs() < 1e-12, "{o:?}");
        assert!((hi.down() - want).abs() < 1e-12, "{o:?}");
    }

    fn ratio(x: f64) -> Ratio {
        Ratio {
            num: Expansion::of(x),
            den: Expansion::of(1.0),
        }
    }

    /// zzRP 2: an upper bound missing or not shown at or under zero is no positive remnant; with
    /// every lower bound at or under minus half the zone the pieces may cross deeply, so the
    /// decision is not read. One lower bound above it sends the remnant to the elbows.
    #[test]
    fn a_remnant_needs_a_lower_bound_above_the_crossing_band() {
        let half = 0.5;
        let crossed = [
            Optimum {
                lo: ratio(-0.5),
                hi: None,
            },
            Optimum {
                lo: ratio(-0.7),
                hi: Some(ratio(0.1)),
            },
        ];
        assert_eq!(decide(&crossed, half), Decided::Read(None));
        let near = [
            Optimum {
                lo: ratio(-0.4),
                hi: None,
            },
            Optimum {
                lo: ratio(-0.7),
                hi: Some(ratio(0.1)),
            },
        ];
        assert_eq!(decide(&near, half), Decided::Elbows);
    }

    /// The sides of the box `[-0.75, 0.75] x [-1, 1]^2` (0 to 5: +x, -x, +y, -y, +z, -z) and
    /// the cut `x = 0` both ways (6: `x <= 0`, 7: `x >= 0`).
    fn split_box() -> Pieces {
        let side = |n: Vec3, q: Vec3| (n, q, Vec::new());
        Pieces {
            sides: vec![
                side(v(1.0, 0.0, 0.0), v(0.75, 0.0, 0.0)),
                side(v(-1.0, 0.0, 0.0), v(-0.75, 0.0, 0.0)),
                side(v(0.0, 1.0, 0.0), v(0.0, 1.0, 0.0)),
                side(v(0.0, -1.0, 0.0), v(0.0, -1.0, 0.0)),
                side(v(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0)),
                side(v(0.0, 0.0, -1.0), v(0.0, 0.0, -1.0)),
                side(v(1.0, 0.0, 0.0), v(0.0, 0.0, 0.0)),
                side(v(-1.0, 0.0, 0.0), v(0.0, 0.0, 0.0)),
            ],
            terms: vec![vec![1, 2, 3, 4, 5, 6], vec![0, 2, 3, 4, 5, 7]],
            pairs: Vec::new(),
        }
    }

    /// zzRP 1: the box split at `x = 0` into halves of inradius 0.375 holds a ball of 0.75. The
    /// foot of a centre on the cut lies in the other half for every centre, a case to keep: the
    /// test of the half's own cut against itself is the identity `0 <= 0`, which read with the
    /// depth's share skipped every case (gone at half 0.5). Not under 0.5; under 0.8.
    #[test]
    fn a_split_box_holds_the_ball_across_its_cut() {
        let pieces = split_box();
        let d = [0.0; 8];
        let mut budget = Budget::new(1 << 40);
        let o = v(0.0, 0.0, 0.0);
        assert!(!elbow_bound(o, 2.0, &pieces, &d, 0.5, &mut budget).unwrap());
        assert!(elbow_bound(o, 2.0, &pieces, &d, 0.8, &mut budget).unwrap());
    }

    /// zzRP 1: a constant row that holds is left out of the depth of a region (the box
    /// `[-0.75, 0.75] x [-1, 1]^2`, depth 0.75, with the identity `x - x <= 0`); one that
    /// fails empties it.
    #[test]
    fn a_constant_row_leaves_the_depth_of_a_region() {
        let pieces = split_box();
        let part = |i: usize, k: f64| -> Part {
            let (n, q, _) = pieces.sides[i].clone();
            (k, n, q, 0.0)
        };
        let mut rows: Choice = (0..6).map(|i| (vec![part(i, 1.0)], 0.0)).collect();
        rows.push((vec![part(6, 1.0), part(6, -1.0)], 0.0));
        let o = v(0.0, 0.0, 0.0);
        let Made::Rows(region) = super::programme(o, &rows, 2.0, true) else {
            panic!("a region")
        };
        assert_eq!(region.rows.len(), 6);
        let mut budget = Budget::new(1 << 30);
        let depth = upper(&region, &mut budget).unwrap().unwrap();
        assert_eq!(depth.cmp_to(0.75), Ordering::Equal);
        // `0 <= -0.75`: the side x <= 0.75 against x <= 0
        rows.push((vec![part(6, 1.0), part(0, -1.0)], 0.0));
        assert!(matches!(super::programme(o, &rows, 2.0, true), Made::Empty));
    }
}
