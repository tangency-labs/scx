// Written for solidcorex. Apache-2.0.
//! A blend's rail beside the far edge of its plane face (row `PF6353`): how much of the face is
//! left past the rail, signed, and where the rail leaves the face at that edge's end. A round's,
//! and a chamfer's alike (row `PF7133`): between planes a chamfer's rails are the feet of the
//! point that stands off each plane by its offset, as a ball's centre does by its radius.
//!
//! A round exactly as wide as its face has its rail on the face's far edge, and which side of
//! the edge it falls on decides the body: on the face it rolls on down it, off the face it rolls
//! over. That side is read here once, for the trace ([`crate::trace`]'s `rests`) and for the
//! leave ([`crate::leave`]) alike, from the face's depth at a point and the round's setback, both
//! measured in the section from the line the two faces meet on, before any foot is placed in
//! the model's coordinates. The products and differences are exact ([`Expansion`]), so the depth
//! left is good to its own last places wherever the part stands.
//!
//! **The coordinates' rounding.** A vertex of a part placed off the origin is itself rounded, so
//! a face 10 deep may be stored a last place shallower than 10, and a round of 10 on it is still
//! the round as wide as the face. The rail is taken on the face where the setback is past the
//! stored depth by no more than that rounding, read across the face only ([`Left::slack`]):
//! moving a part along the edge changes nothing. That allowance is the coordinates' alone. The
//! comparison with it is exact ([`Wedge::reaches`]), in a turned or leaning wedge too, so the
//! width of an enclosure computed on the way never adds to it.
//!
//! **What is proved.** Read for a constant size between two planes along a [`Curve::Line`]
//! spine of one piece, and no other ([`offsets`]): the ball's centre then runs on the line both planes' offsets
//! meet on, so the rail is a line, the foot of station `t` at a place affine in `t`. A rail that
//! looks straight at samples is not one. The rail and the surface across are then a line and a
//! plane or a cylinder, whose crossing is closed form ([`Wedge::crossing`]).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Blend, Section, Size};
use scx_surface::{Cylinder, Surface};

type Exact3 = [Expansion; 3];

/// `v`'s components, exactly.
fn exact(v: Vec3) -> Exact3 {
    [v.x, v.y, v.z].map(Expansion::of)
}

/// `p - q`, exactly.
fn between(p: Point3, q: Point3) -> Exact3 {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| Expansion::difference(a, b))
}

fn dot([a, b, c]: &Exact3, [x, y, z]: &Exact3) -> Expansion {
    a.mul(x).add(&b.mul(y)).add(&c.mul(z))
}

fn cross([a, b, c]: &Exact3, [x, y, z]: &Exact3) -> Exact3 {
    [
        b.mul(z).sub(&c.mul(y)),
        c.mul(x).sub(&a.mul(z)),
        a.mul(y).sub(&b.mul(x)),
    ]
}

/// Whether `v`'s length is exactly 1.
fn is_unit(v: &Exact3) -> bool {
    dot(v, v).sub(&Expansion::of(1.0)).sign() == 0
}

/// The value, a point where it is a double.
fn read(x: &Expansion) -> Ivl {
    x.exact_double().map_or_else(|| x.enclosure(), Ivl::from)
}

/// The root of `x`, a point where it is a double.
fn root(x: &Expansion) -> Ivl {
    let r = read(x).sqrt_ulp();
    let m = Expansion::of(r.mid());
    if m.mul(&m).sub(x).sign() == 0 {
        Ivl::from(r.mid())
    } else {
        r
    }
}

/// The sign of `p + q sqrt(b)`, `b` above zero, exactly.
fn sign_with_root(p: &Expansion, q: &Expansion, b: &Expansion) -> i32 {
    let (of_p, of_q) = (p.sign(), q.sign());
    if of_p * of_q >= 0 {
        return (of_p + of_q).signum();
    }
    // they pull apart: the longer one's
    of_p * p.mul(p).sub(&q.mul(q).mul(b)).sign()
}

/// The sign of `q sqrt(b) + r sqrt(c)`, `b` and `c` above zero, exactly.
fn sign_of_roots([q, b]: [&Expansion; 2], [r, c]: [&Expansion; 2]) -> i32 {
    let (of_q, of_r) = (q.sign(), r.sign());
    if of_q * of_r >= 0 {
        return (of_q + of_r).signum();
    }
    of_q * q.mul(q).mul(b).sub(&r.mul(r).mul(c)).sign()
}

/// The sign of `p + q sqrt(b) + r sqrt(c)`, `b` and `c` above zero, exactly.
fn sign_with_roots(p: &Expansion, [q, b]: [&Expansion; 2], [r, c]: [&Expansion; 2]) -> i32 {
    let (of_pq, of_r) = (sign_with_root(p, q, b), r.sign());
    if of_pq * of_r >= 0 {
        return (of_pq + of_r).signum();
    }
    // `(p + q sqrt(b))^2 - r^2 c`
    let plain = p.mul(p).add(&q.mul(q).mul(b)).sub(&r.mul(r).mul(c));
    let pq = p.mul(q);
    of_pq * sign_with_root(&plain, &pq.add(&pq), b)
}

/// `a + b`, each end read from its exact sum.
fn sum(a: Ivl, b: Ivl) -> Ivl {
    if !(a.is_finite() && b.is_finite()) {
        return Ivl::whole();
    }
    let end = |x: f64, y: f64| read(&Expansion::difference(x, -y));
    Ivl::new(end(a.lo, b.lo).lo, end(a.hi, b.hi).hi)
}

/// A product with 0, 1 and -1 exact, as an axis's parts are ([`Ivl::mul_ulp`]).
trait By {
    fn by(self, b: Ivl) -> Ivl;
}

impl By for Ivl {
    fn by(self, b: Ivl) -> Ivl {
        let minus = Ivl::from(-1.0);
        if self == minus {
            neg(b)
        } else if b == minus {
            neg(self)
        } else {
            self.mul_ulp(b)
        }
    }
}

fn neg(a: Ivl) -> Ivl {
    Ivl::new(-a.hi, -a.lo)
}

/// Every value of either sign up to `most`.
fn within(most: f64) -> Ivl {
    Ivl::new(-most, most)
}

fn half_ulp(x: f64) -> f64 {
    0.5 * (x.abs().next_up() - x.abs())
}

/// `p + q sqrt(b) + u sqrt(a) + v sqrt(c)`, with `a`, `b` and `c` above zero ([`Wedge::over`],
/// [`Wedge::within`]).
struct Over {
    p: Expansion,
    q: Expansion,
    u: Expansion,
    v: Expansion,
    a: Expansion,
    b: Expansion,
    c: Expansion,
}

impl Over {
    /// Its sign, each root read as a double and an enclosure of what is left of it; `None` where
    /// that does not tell.
    fn near(&self) -> Option<i32> {
        let mut plain = self.p.clone();
        let mut rest = Ivl::from(0.0);
        for (by, x) in [(&self.q, &self.b), (&self.u, &self.a), (&self.v, &self.c)] {
            let whole = root(x);
            let m = Expansion::of(whole.mid());
            plain = plain.add(&by.mul(&m));
            // sqrt(x) - m = (x - m^2) / (sqrt(x) + m)
            let left = read(&x.sub(&m.mul(&m))).div_ulp(sum(whole, Ivl::from(whole.mid())));
            rest = sum(rest, read(by).by(left));
        }
        let all = sum(read(&plain), rest);
        if all.lo > 0.0 {
            Some(1)
        } else if all.hi < 0.0 {
            Some(-1)
        } else {
            (all == Ivl::from(0.0)).then_some(0)
        }
    }

    /// Its sign, by squaring where its two parts pull apart.
    fn exact(&self) -> i32 {
        let Self {
            p,
            q,
            u,
            v,
            a,
            b,
            c,
        } = self;
        let (first, second) = (sign_with_root(p, q, b), sign_of_roots([u, a], [v, c]));
        if first * second >= 0 {
            return (first + second).signum();
        }
        // `(p + q sqrt(b))^2 - (u sqrt(a) + v sqrt(c))^2`
        let plain = p
            .mul(p)
            .add(&q.mul(q).mul(b))
            .sub(&u.mul(u).mul(a).add(&v.mul(v).mul(c)));
        let (pq, uv) = (p.mul(q), u.mul(v));
        let two = Expansion::of(2.0);
        let both = a.mul(c);
        first * sign_with_roots(&plain, [&pq.mul(&two), b], [&uv.mul(&two).neg(), &both])
    }

    /// Its sign: by [`Over::near`], squared out only where that does not tell.
    fn sign(&self) -> i32 {
        // perf: squared out only where two doubles a root do not tell, some 1e-30 from equal;
        // a wedge whose roots are doubles is told by them at equality too
        self.near().unwrap_or_else(|| self.exact())
    }
}

/// What [`Wedge::crossing`] finds along the rail.
struct Along {
    /// The place from beside `w`, along the edge's direction.
    s: Ivl,
    contact: Option<Ivl>,
}

/// What is left of a face past a round's rail at a point of it ([`Wedge::left`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Left {
    /// The point's depth across the face less the setback, enclosed from the stored planes and
    /// point: negative where the rail lies past the point.
    pub(crate) depth: Ivl,
    /// How far the depth may be off by the rounding of the stored coordinates across the face.
    pub(crate) slack: f64,
    /// Whether the depth is `-slack` or more, of the exact depth, not of its enclosure.
    pub(crate) reaches: bool,
}

impl Left {
    /// Whether the rail is on the face there: not past the point by more than the coordinates'
    /// rounding. The one reading of the side, for the trace and the leave.
    pub(crate) fn on_face(self) -> bool {
        self.reaches
    }
}

/// Where a rail crosses a surface, or passes it nearest ([`Wedge::crossing`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    /// The spine parameters holding the crossing; with a `contact`, the rail's nearest pass and
    /// any crossing there is.
    pub(crate) t: Ivl,
    pub(crate) point: Point3,
    /// How far what `t` holds is from `point` at most.
    pub(crate) bound: f64,
    /// `None` where the stored rail is proved to meet the stored surface. Else how far outside
    /// the surface the rail passes at its nearest, enclosed: above zero they are proved to miss,
    /// and an enclosure that holds zero leaves it unsettled.
    pub(crate) contact: Option<Ivl>,
}

/// How far the point whose feet are the rails stands off each support, the same at every
/// station: a round's radius twice, a chamfer's two offsets. `None` for a law, a chord width, or
/// a chamfer held at every station.
pub(crate) fn offsets(blend: &Blend) -> Option<[f64; 2]> {
    match blend.size() {
        Size::Constant(r) => Some([r.mm(); 2]),
        Size::Offsets(o) => Some(o.map(scx_num::units::Length::mm)),
        _ => None,
    }
}

/// Whether `blend` is a round of one radius, tangent to its supports where a ball touches them:
/// not a chamfer, nor a law's.
pub(crate) fn is_round(blend: &Blend) -> bool {
    matches!(blend.size(), Size::Constant(_)) && blend.section() != Section::Chord
}

/// The two planes of a constant blend along a line, seen from the plane its rail `j` is on.
pub(crate) struct Wedge {
    /// A point of the rail's plane and of the other, and their unit normals as stored.
    origins: [Point3; 2],
    n: [Exact3; 2],
    /// Whether both planes are square to an axis.
    square: bool,
    /// The edge's line, on the spine's parameter: its origin and derivative.
    line: (Point3, Vec3),
    /// `n_0 x n_1`, along the edge, and its length (the sine of the wedge).
    along: Exact3,
    sine: Ivl,
    /// `n_0 . n_1`.
    cosine: Expansion,
    /// The unit direction in the rail's plane from the edge to the rail.
    across: [Ivl; 3],
    /// `1` or `-1`: `across` is this times `|n_0|^2 n_1 - (n_0 . n_1) n_0`, normalised.
    sign: f64,
    /// The centre's offsets off the rail's plane and off the other: a round's radius twice.
    r: [f64; 2],
    setback: Ivl,
    /// `1` or `-1`: the setback is `(r_1 |n_0| |n_1| - side r_0 n_0 . n_1) / |n_0 x n_1|`.
    side: f64,
}

impl Wedge {
    /// The wedge of `blend` at its support `j`; `over` leads from the edge to the rail, as a
    /// station reads it. `None` where the rail is not proved a line whose foot runs evenly along
    /// the spine (the module docs).
    pub(crate) fn of(blend: &Blend, j: usize, over: Vec3) -> Option<Self> {
        let r = offsets(blend)?;
        let other = 1_usize.checked_sub(j)?;
        let Curve::Line(line) = blend.spine().single()? else {
            return None;
        };
        let plane = |k: usize| {
            let s = blend.supports().get(k)?;
            match s.surface() {
                Surface::Plane(p) if s.lead().is_none() => {
                    Some((p.frame().origin(), *p.frame().z()))
                }
                _ => None,
            }
        };
        let planes = [plane(j)?, plane(other)?];
        let r = [*r.get(j)?, *r.get(other)?];
        Self::between(planes, (line.origin(), line.direction()), r, over)
    }

    /// [`Wedge::of`], the rail's side read at the station `t`: `Some` proves the rail `j` a
    /// line, and a round ([`is_round`]) a ball of one radius that touches its plane along it.
    pub(crate) fn at(blend: &Blend, j: usize, t: f64) -> Option<Self> {
        let s = blend.supports().get(j)?;
        let foot = s.surface().point(s.rail().point(t));
        let Curve::Line(line) = blend.spine().single()? else {
            return None;
        };
        Self::of(blend, j, foot - line.point(t))
    }

    /// [`Wedge::of`] from the numbers alone: a point and the normal of the rail's plane and of
    /// the other, the edge's line, and the centre's offsets off the two.
    fn between(
        planes: [(Point3, Vec3); 2],
        line: (Point3, Vec3),
        r: [f64; 2],
        over: Vec3,
    ) -> Option<Self> {
        let n = planes.map(|(_, n)| exact(n));
        let [n0, n1] = &n;
        let along = cross(n0, n1);
        let square = dot(&along, &along);
        let cosine = dot(n0, n1);
        let sine = root(&square);
        // planes nearly parallel bound no wedge read so
        if !(sine.lo > 1e-3) {
            return None;
        }
        // across the face: n_1 less its part along n_0
        let own = dot(n0, n0);
        let raw: Vec<Expansion> = n1
            .iter()
            .zip(n0)
            .map(|(b, a)| own.mul(b).sub(&cosine.mul(a)))
            .collect();
        let raw: Exact3 = raw.try_into().ok()?;
        let length = root(&dot(&raw, &raw));
        let toward = dot(&raw, &exact(over));
        let sign = f64::from(toward.sign());
        if sign == 0.0 {
            return None;
        }
        let across = raw.map(|c| read(&c).div_ulp(length).by(Ivl::from(sign)));
        // the ball's setback is r tan(a / 2) or r cot(a / 2), `a` the angle between the stored
        // normals, by the side of each plane it lies on: the one the station's foot is at
        // (a chamfer's unequal offsets, `(r_1 - r_0 cos) / sin`, the same at equal ones)
        let one = root(&own).by(root(&dot(n1, n1)));
        let c = read(&cosine);
        let width = over.length();
        let back = |c: Ivl| {
            let [r0, r1] = r;
            if r0 == r1 {
                Ivl::from(r0).by(sine.div_ulp(sum(one, c)))
            } else {
                sum(Ivl::from(r1).by(one), neg(Ivl::from(r0).by(c))).div_ulp(sine)
            }
        };
        let (setback, side) = [(c, 1.0), (neg(c), -1.0)]
            .map(|(c, side)| (back(c), side))
            .into_iter()
            .min_by(|(a, _), (b, _)| (a.mid() - width).abs().total_cmp(&(b.mid() - width).abs()))?;
        if !((setback.mid() - width).abs() <= 1e-6 * width) {
            return None;
        }
        Some(Self {
            origins: planes.map(|(o, _)| o),
            n,
            square: planes
                .iter()
                .all(|(_, n)| [n.x, n.y, n.z].iter().all(|c| *c == 0.0 || c.abs() == 1.0)),
            line,
            along,
            sine,
            cosine,
            across,
            sign,
            r,
            setback,
            side,
        })
    }

    /// The rounding of a stored coordinate `x`: half a last place in a wedge square to the
    /// axes; in another each is the result of a turn, a sum of three products (`gamma(4)`).
    fn rounding(&self, x: f64) -> f64 {
        if self.square {
            half_ulp(x)
        } else {
            gamma(4) * x.abs()
        }
    }

    /// What is left past the rail at `w` ([`Wedge::left`]) as the stored numbers have it, exactly:
    /// the depth less the setback before either is rounded. `None` where a length it divides by
    /// is not exactly 1: the wedge is not square, or a normal is not a unit.
    fn left_exactly(&self, w: Point3) -> Option<Expansion> {
        let [n0, n1] = &self.n;
        let units = self.cosine.sign() == 0 && [n0, n1, &self.along].into_iter().all(is_unit);
        // the setback is then the offset off the other plane, and `across` is `n_1` by the sign
        let [_, o1] = self.origins;
        let [_, r1] = self.r;
        units.then(|| {
            Expansion::of(self.sign)
                .mul(&dot(n1, &between(w, o1)))
                .sub(&Expansion::of(r1))
        })
    }

    /// Whether the depth less the setback is `-slack` or more, exactly. `from` is the depth times
    /// `sign |n_0| |n_0 x n_1|` ([`Wedge::left`]).
    fn reaches(&self, from: &Expansion, slack: f64) -> bool {
        if !slack.is_finite() {
            return false;
        }
        self.over(from, slack).sign() >= 0
    }

    /// The depth less the setback and the slack, times `sqrt(A S)`, which is above zero.
    ///
    /// With `A = |n_0|^2`, `B = |n_1|^2`, `C = n_0 . n_1` and `S = |n_0 x n_1|^2 = A B - C^2`, the
    /// setback is `(r_1 sqrt(A B) - side r_0 C) / sqrt(S)`, so it is
    ///
    /// `(sign from - r_1 A sqrt(B)) + sqrt(A) (side r_0 C + slack sqrt(S))`.
    ///
    /// Between perpendicular normals (`C = 0`) that is the signed depth against
    /// `(r_1 - slack) |n_1|`.
    fn over(&self, from: &Expansion, slack: f64) -> Over {
        let [n0, n1] = &self.n;
        let a = dot(n0, n0);
        let [r0, r1] = self.r.map(Expansion::of);
        Over {
            p: Expansion::of(self.sign).mul(from),
            q: r1.mul(&a).neg(),
            u: Expansion::of(self.side).mul(&r0).mul(&self.cosine),
            v: Expansion::of(slack),
            c: a.mul(&dot(&self.along, &self.along)),
            a,
            b: dot(n1, n1),
        }
    }

    /// Whether the rail passes cylinder `c` no farther outside than `most`, exactly. `m` is the
    /// edge's direction by the axis, `side` the sign of `w`'s distance from the axis along it.
    ///
    /// With `A`, `B`, `C` and `S` as in [`Wedge::over`], `p_k = n_k . (w - o_k)`, `M = |m|^2` and
    /// `D = m . (A n_1 - C n_0)`, a point of the planes' common line is
    /// `w + ((p_1 C - p_0 B) n_0 + (p_0 C - p_1 A) n_1) / S`, and the rail lies off that line by
    /// `sign (r_1 sqrt(B) - side r_0 C / sqrt(A)) (A n_1 - C n_0) / S`. So the rail's distance `h`
    /// from the axis along `m` has
    /// `S sqrt(M) h = K + sign D (r_1 sqrt(B) - side r_0 C sqrt(A) / A)`, with
    /// `K = S m . (w - axis) + (p_1 C - p_0 B) m . n_0 + (p_0 C - p_1 A) m . n_1`, and
    /// `R + most - side_w h` has the sign of itself times `A S sqrt(M)`, a sum of three roots.
    fn within(&self, w: Point3, c: &Cylinder, m: &Exact3, side: f64, most: f64) -> bool {
        if !most.is_finite() {
            return false;
        }
        let [n0, n1] = &self.n;
        let [o0, o1] = self.origins;
        let (p0, p1) = (dot(n0, &between(w, o0)), dot(n1, &between(w, o1)));
        let (a, b, cos) = (dot(n0, n0), dot(n1, n1), &self.cosine);
        let s = dot(&self.along, &self.along);
        let (m0, m1) = (dot(m, n0), dot(m, n1));
        let line = s
            .mul(&dot(m, &between(w, c.frame().origin())))
            .add(&p1.mul(cos).sub(&p0.mul(&b)).mul(&m0))
            .add(&p0.mul(cos).sub(&p1.mul(&a)).mul(&m1));
        let across = a.mul(&m1).sub(&cos.mul(&m0));
        // `-side_w sign D`
        let foot = Expansion::of(-side * self.sign).mul(&across);
        let [r0, r1] = self.r.map(Expansion::of);
        let over = Over {
            p: Expansion::of(-side).mul(&a).mul(&line),
            q: foot.mul(&r1).mul(&a),
            u: foot.mul(&r0).mul(cos).mul(&Expansion::of(-self.side)),
            v: Expansion::of(c.radius().mm())
                .add(&Expansion::of(most))
                .mul(&s)
                .mul(&a),
            a,
            b,
            c: dot(m, m),
        };
        over.sign() >= 0
    }

    /// What is left of the rail's face past the rail at `w`, a point of it.
    pub(crate) fn left(&self, w: Point3) -> Left {
        let [o0, o1] = self.origins;
        let [n0, n1] = &self.n;
        let [r0, r1] = [between(w, o0), between(w, o1)];
        // `w` from the planes' common line, across the face: `(|n_0|^2 n_1 - (n_0 . n_1) n_0)`
        // is zero along that line, and on it where both planes' own forms are
        let own = dot(n0, n0);
        let from = own.mul(&dot(n1, &r1)).sub(&self.cosine.mul(&dot(n0, &r0)));
        let length = root(&own).by(self.sine);
        let depth = read(&from).div_ulp(length).by(Ivl::from(self.sign));
        // the stored coordinates' rounding, across the face
        let of = |x: f64| self.rounding(x);
        // the rail's own plane places the line the two meet on only where they are not square
        let lean = read(&self.cosine).mag();
        let coordinates = [
            (self.across[0], w.x, o0.x, o1.x),
            (self.across[1], w.y, o0.y, o1.y),
            (self.across[2], w.z, o0.z, o1.z),
        ];
        let mut slack: f64 = coordinates
            .iter()
            .map(|(u, w, a, b)| u.mag() * (of(*w) + lean * of(*a) + of(*b)))
            .sum();
        if !self.square {
            // the stored normals' own, on the lengths read by them
            slack += self.rounding(self.setback.hi + depth.mag()) / self.sine.lo;
        }
        let depth = self
            .left_exactly(w)
            .map_or_else(|| sum(depth, neg(self.setback)), |x| read(&x));
        // perf: exactly only where the enclosure does not tell
        let reaches = if depth.lo >= -slack {
            true
        } else if depth.hi < -slack {
            false
        } else {
            self.reaches(&from, slack)
        };
        Left {
            depth,
            slack,
            reaches,
        }
    }

    /// How far inside cylinder `c` the rail passes beside `w`, a point of its face (negative: how
    /// far outside), the stored numbers' own value to a last place of itself, so its sign is
    /// proved, zero included. `m` is the edge's direction by the axis, `below` whether `w` is on the
    /// negative side of the axis along it. `None` where a length it divides by is not exactly 1:
    /// the wedge is not square, or a normal, or the axis against the edge, is not.
    fn inside(&self, w: Point3, c: &Cylinder, m: &Exact3, below: bool) -> Option<Ivl> {
        let left = self.left_exactly(w).filter(|_| is_unit(m))?;
        let sign = Expansion::of(self.sign);
        let [n0, n1] = &self.n;
        let [o0, _] = self.origins;
        let off = dot(n0, &between(w, o0));
        // the rail beside `w`, less `w`, along `m`
        let shift = left.mul(&sign).mul(&dot(n1, m)).add(&off.mul(&dot(n0, m)));
        let at = dot(&between(w, c.frame().origin()), m).sub(&shift);
        let far = if below { at.neg() } else { at };
        Some(read(&Expansion::of(c.radius().mm()).sub(&far)))
    }

    /// The rail's crossing of `surface` nearest `w`, a point of the rail's face and of `surface`
    /// that the rail passes at [`Wedge::left`]'s depth `left`, across the face's edge that leaves
    /// `w` toward `next` (a point a little way along it): closed form, a line with a plane or a
    /// cylinder.
    ///
    /// A rail along a line the cylinder touches has two crossings, one either side of `w`, that
    /// run together where the rail is on that line (a double root): each is `sqrt(2 R left)` from
    /// `w`, so its place is held to the root of what the depth is. The one on the edge's side
    /// is taken.
    ///
    /// That the two meet is proved from the stored data alone ([`Wedge::inside`]). Where it is not,
    /// but the rail is read on the face ([`Left::on_face`]) and passes outside by no more than the
    /// coordinates' rounding, no crossing is claimed: the place is the rail's nearest pass, and how
    /// far off the surface that is goes with it ([`Crossing::contact`]). That comparison is of the
    /// stored numbers' own miss, exact where the enclosure of it does not tell ([`Wedge::within`]):
    /// the enclosure's width is never spent as an allowance.
    ///
    /// `None` where the two miss by more than the rounding, run along each other, or for another
    /// surface.
    pub(crate) fn crossing(
        &self,
        surface: &Surface,
        w: Point3,
        left: Left,
        next: Point3,
    ) -> Option<Crossing> {
        let sine = self.sine;
        let unit = |v: &Exact3| {
            let v = v.clone();
            v.map(|c| read(&c).div_ulp(sine))
        };
        let d = unit(&self.along);
        let ivl = |v: &Exact3| {
            let v = v.clone();
            v.map(|c| read(&c))
        };
        let dots = |a: &[Ivl; 3], b: &[Ivl; 3]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| x.by(*y))
                .fold(Ivl::from(0.0), sum)
        };
        // the rail beside `w`: back across the face by what is left, and onto the plane where
        // `w` stands off it
        let [o0, _] = self.origins;
        let [n0, _] = &self.n;
        let off = neg(read(&dot(n0, &between(w, o0))));
        let off = if is_unit(n0) {
            off
        } else {
            off.div_ulp(read(&dot(n0, n0)))
        };
        let normal = ivl(n0);
        let back = neg(left.depth);
        let beside = |v: &[Ivl; 3]| sum(back.by(dots(&self.across, v)), off.by(dots(&normal, v)));
        // the crossing's place along `d` from there
        let Along { s, contact } = match surface {
            Surface::Plane(p) => {
                let m = exact(*p.frame().z());
                let rate = read(&dot(&self.along, &m)).div_ulp(sine);
                if !(rate.mig() > 1e-6) {
                    return None;
                }
                let g = sum(
                    read(&dot(&m, &between(w, p.frame().origin()))),
                    beside(&ivl(&m)),
                );
                Along {
                    s: neg(g.div_ulp(rate)),
                    contact: None,
                }
            }
            Surface::Cylinder(c) => {
                let axis = exact(*c.frame().z());
                let from = between(w, c.frame().origin());
                // square to both lines: the rail's distance from the axis is read along it
                let m = cross(&self.along, &axis);
                let size = root(&dot(&m, &m));
                let ax = root(&dot(&axis, &axis));
                let turn = size.div_ulp(sine.by(ax));
                if !(turn.lo > 1e-6) {
                    return None;
                }
                let m_unit = ivl(&m).map(|c| c.div_ulp(size));
                let at_w = read(&dot(&from, &m)).div_ulp(size);
                // the axis on the side of positive distance
                let side = Ivl::from(if at_w.mid() < 0.0 { -1.0 } else { 1.0 });
                let far = at_w.by(side);
                let shift = beside(&m_unit).by(side);
                let radius = Ivl::from(c.radius().mm());
                // how far inside the cylinder the rail passes: the part at `w` first, which is
                // nothing where the edge touches the cylinder there
                let inside = self
                    .inside(w, c, &m, at_w.mid() < 0.0)
                    .unwrap_or_else(|| sum(sum(radius, neg(far)), neg(shift)));
                let contact = if inside.lo >= 0.0 {
                    None
                } else {
                    // the axis's and the radius's own rounding, square to the rail, and the
                    // face's: the sum's lower end, which is it where it is a double
                    let o = c.frame().origin();
                    let loose = [(w.x, o.x), (w.y, o.y), (w.z, o.z)]
                        .iter()
                        .zip(m_unit)
                        .map(|((w, o), m)| {
                            let each = sum(self.rounding(*w).into(), self.rounding(*o).into());
                            Ivl::from(m.mig()).by(each)
                        })
                        .fold(Ivl::from(left.slack), sum);
                    let most = sum(loose, self.rounding(radius.hi).into()).lo;
                    let meets = if inside.lo >= -most {
                        true
                    } else if inside.hi < -most {
                        false
                    } else {
                        self.within(w, c, &m, side.lo, most)
                    };
                    if !left.on_face() || !meets {
                        return None;
                    }
                    Some(neg(inside))
                };
                // no half chord where they miss: the nearest pass
                let inside = Ivl::new(inside.lo.max(0.0), inside.hi.max(0.0));
                let h = sum(far, shift);
                let half = inside.by(sum(radius, h)).sqrt_ulp().div_ulp(turn);
                // the middle of the two: the rail's nearest point to the axis
                let a = ivl(&axis).map(|c| c.div_ulp(ax));
                let to = |v: &[Ivl; 3], exactly: Ivl| sum(exactly, beside(v));
                let lean = read(&dot(&self.along, &axis)).div_ulp(sine.by(ax));
                let along = to(&d, read(&dot(&from, &self.along)).div_ulp(sine));
                let height = to(&a, read(&dot(&from, &axis)).div_ulp(ax));
                let middle = neg(sum(along, neg(height.by(lean))).div_ulp(turn.by(turn)));
                let [low, high] = [sum(middle, neg(half)), sum(middle, half)];
                let onward = dot(&self.along, &between(next, w)).sign() > 0;
                let upper = if middle.mid().abs() <= 0.5 * half.mid() || half.lo == 0.0 {
                    onward
                } else {
                    high.mid().abs() < low.mid().abs()
                };
                Along {
                    s: if upper { high } else { low },
                    contact,
                }
            }
            _ => return None,
        };
        if !s.is_finite() {
            return None;
        }
        // the point, and its bound from the enclosure of each coordinate
        let mut at = [Ivl::from(0.0); 3];
        for (x, ((w, u), (n, d))) in at.iter_mut().zip(
            [w.x, w.y, w.z]
                .into_iter()
                .zip(self.across)
                .zip(normal.into_iter().zip(d)),
        ) {
            let moved = sum(sum(back.by(u), off.by(n)), s.by(d));
            *x = sum(Ivl::from(w), moved);
        }
        let [x, y, z] = at;
        let point = Point3::new(x.mid(), y.mid(), z.mid());
        let most = |i: Ivl| (i.hi - i.mid()).max(i.mid() - i.lo).next_up();
        let reach = |i: Ivl| if i.lo == i.hi { 0.0 } else { most(i) };
        let bound = norm3_upper([x, y, z].map(reach));
        // the station whose plane, square to the edge's line, holds the ball's centre there:
        // the foot, and the centre its offset off it along the normal
        let (origin, rate) = self.line;
        let rate = exact(rate);
        let speed = read(&dot(&rate, &rate));
        let [n0x, _] = &self.n;
        let tilt = read(&dot(n0x, &rate)).mag();
        let r = ivl(&rate);
        let along = sum(read(&dot(&between(w, origin), &rate)), beside(&r));
        let along = sum(along, s.by(dots(&d, &r)));
        let along = if tilt == 0.0 {
            along
        } else {
            let [r0, _] = self.r;
            sum(along, within((r0.abs() * tilt).next_up().next_up()))
        };
        let t = along.div_ulp(speed);
        (t.is_finite() && bound.is_finite()).then_some(Crossing {
            t,
            point,
            bound,
            contact,
        })
    }
}

#[cfg(test)]
mod tests;
