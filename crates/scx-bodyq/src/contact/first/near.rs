// Written for solidcorex. Apache-2.0.
//! The nearest points of two parts at one place of the way ([`near`]).

use scx_brep::{Edge, EdgeShape, Entity, Face, UvSide, Vertex};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::{Cell, Foot, Of, Part, Piece, ROUND, Witness, curve_rounding, surface_rounding};
use super::apart::{Pair, Span};
use super::travel::Pose;
use crate::error::{BodyqError, BodyqUnsupported};
use crate::geom::{curve_foot, surface_foot};

/// Newton's steps towards the least distance of two parts, and how often one of them is cut to a
/// quarter where it leads up.
const STEPS: usize = 16;
const HALVED: u32 = 4;

/// The share of a parameter's own length under which the square of the distance counts as flat.
const FLAT: f64 = 1e-14;

/// The share of the way to a cell's middle by which a point of it is tried for the face.
const INWARD: f64 = 1.0 / 1_048_576.0;

/// A point of a part, by its parameters.
#[derive(Clone, Copy)]
pub(super) enum At<'a> {
    Face(Face<'a>),
    Edge(Edge<'a>, &'a Curve, f64),
    /// The one point of a collapsed edge.
    Still(Edge<'a>),
}

/// A point of a boundary, where its own body lies.
#[derive(Clone, Copy)]
pub(super) struct On<'a> {
    pub(super) at: At<'a>,
    pub(super) point: Point3,
    /// Its parameters: of a surface, or of a curve and 0.
    pub(super) x: [f64; 2],
    /// How far it may be from the stored geometry's own point.
    pub(super) off: f64,
    /// Whether it is a point of the boundary, and not one of a face's surface past its edges.
    pub(super) real: bool,
    /// Whether it is one at least to coincidence.
    pub(super) close: bool,
}

impl<'a> On<'a> {
    /// The vertex it is, for the end of an edge.
    pub(super) fn corner(&self) -> Option<Vertex<'a>> {
        match self.at {
            At::Face(..) => None,
            At::Edge(e, _, t) => match e.shape() {
                EdgeShape::Curve { interval, .. } if t <= interval.min() => Some(e.start()),
                EdgeShape::Curve { interval, .. } if t >= interval.max() => Some(e.end()),
                _ => None,
            },
            At::Still(e) => Some(e.start()),
        }
    }

    pub(super) fn entity(&self) -> Entity {
        match (self.corner(), self.at) {
            (Some(v), _) => Entity::Vertex(v.id()),
            (_, At::Face(f)) => Entity::Face(f.id()),
            (_, At::Edge(e, ..) | At::Still(e)) => Entity::Edge(e.id()),
        }
    }
}

/// Two points, one of each part, with the second body at the middle of a span.
#[derive(Clone, Copy)]
pub(super) struct Near<'a> {
    pub(super) a: On<'a>,
    pub(super) b: On<'a>,
    /// Where the second body's point is then.
    pub(super) moved: Point3,
    /// How far apart they are, rounded up.
    pub(super) gap: f64,
}

impl<'a> Near<'a> {
    /// The two points with the second body as `pose` has it.
    pub(super) fn of(a: On<'a>, b: On<'a>, pose: &Pose) -> Option<Self> {
        let moved = pose.point(b.point);
        let gap = moved.distance(a.point) * (1.0 + ROUND) + a.off + b.off + pose.rounding();
        gap.is_finite().then_some(Self { a, b, moved, gap })
    }

    /// How much nearer the two points come over half the span at the speed they have at its middle.
    pub(super) fn closes(&self, pose: &Pose) -> f64 {
        let v = pose.velocity(self.moved) * pose.half();
        let n = (self.moved - self.a.point).normalized();
        n.map_or_else(|| v.length(), |n| n.dot(v).abs())
    }

    /// Whether both are points of the boundaries, so that the gap is one of the bodies.
    pub(super) fn is_real(&self) -> bool {
        self.a.real && self.b.real
    }

    /// The direction from the first point to the second. `None` where they are one.
    pub(super) fn line(&self) -> Option<Vec3> {
        let n = (self.moved - self.a.point).normalized()?;
        Some(n.as_vec())
    }

    /// Whether both are points of the boundaries to coincidence, so that the gap says how far
    /// apart the parts are.
    pub(super) fn is_close(&self) -> bool {
        self.a.close && self.b.close
    }

    pub(super) fn witness(&self) -> Witness {
        Witness {
            a: Foot {
                entity: self.a.entity(),
                point: self.a.point,
            },
            b: Foot {
                entity: self.b.entity(),
                point: self.moved,
            },
        }
    }
}

/// The nearest points of the pair's two parts that Newton's steps from the middle of the one find,
/// with the second body at the middle of the span. `None` for a node of a face tree, which has no
/// points of its own.
pub(super) fn near<'a>(
    pair: &Pair<'a>,
    span: &Span<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near<'a>>, BodyqError> {
    let (pa, pb) = (&pair.a, &pair.b);
    let Some(b) = middle(pb) else {
        return Ok(None);
    };
    let Some(a) = onto(pa, span.b.point(b.point), budget, stop)? else {
        return Ok(None);
    };
    let Some(b) = onto(pb, span.b.point_back(a.point), budget, stop)? else {
        return Ok(None);
    };
    let first = Near::of(a, b, &span.b);
    let Some([a, b]) = lowered(pa, a.x, pb, b.x, &span.b, budget)? else {
        return Ok(first);
    };
    let near = at(pa, a)
        .zip(at(pb, b))
        .and_then(|(a, b)| Near::of(a, b, &span.b));
    Ok(match (first, near) {
        (Some(f), Some(n)) if f.gap < n.gap => Some(f),
        (f, n) => n.or(f),
    })
}

/// The point of a part at its parameters, with the first and second derivatives by them: for a
/// piece of an edge the second parameter does nothing.
struct Jet {
    p: Point3,
    d: [Vec3; 2],
    dd: [Vec3; 3],
}

impl Jet {
    fn of(part: &Part<'_>, [x, y]: [f64; 2]) -> Option<Self> {
        match part {
            Part::Cell(c) => {
                let s = c.face.surface();
                let uv = Point2::new(x, y);
                let j = s.jet::<2>(uv, [Approach::Above; 2]);
                Some(Self {
                    p: s.point(uv),
                    d: [j.get(1, 0)?, j.get(0, 1)?],
                    dd: [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?],
                })
            }
            Part::Piece(Piece {
                span: Some((c, ..)),
                ..
            }) => {
                let [d, dd] = c.jet::<2>(x, Approach::Above).d;
                Some(Self {
                    p: c.point(x),
                    d: [d, Vec3::ZERO],
                    dd: [dd, Vec3::ZERO, Vec3::ZERO],
                })
            }
            _ => None,
        }
    }

    /// As the first body sees it.
    fn moved(self, by: &Pose) -> Self {
        Self {
            p: by.point(self.p),
            d: self.d.map(|v| by.direction(v)),
            dd: self.dd.map(|v| by.direction(v)),
        }
    }
}

/// The parameters a part has points at.
fn ends(part: &Part<'_>) -> Option<[[f64; 2]; 2]> {
    match part {
        Part::Cell(c) => {
            let (lo, hi) = (c.uv.min(), c.uv.max());
            Some([[lo.x, hi.x], [lo.y, hi.y]])
        }
        Part::Piece(Piece {
            span: Some((_, t0, t1)),
            ..
        }) => Some([[*t0, *t1], [0.0; 2]]),
        _ => None,
    }
}

/// The point of a part at its parameters.
fn at<'a>(part: &Part<'a>, [x, y]: [f64; 2]) -> Option<On<'a>> {
    match part {
        Part::Cell(c) => Some(on_cell(c, Point2::new(x, y))),
        Part::Piece(Piece {
            of: Of::Edge(e),
            span: Some((c, ..)),
            ..
        }) => Some(on_edge(*e, c, x)),
        _ => None,
    }
}

fn dot4(a: [f64; 4], b: [f64; 4]) -> f64 {
    let [a0, a1, a2, a3] = a;
    let [b0, b1, b2, b3] = b;
    a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3
}

fn add4(a: [f64; 4], k: f64, b: [f64; 4]) -> [f64; 4] {
    let [a0, a1, a2, a3] = a;
    let [b0, b1, b2, b3] = b;
    [a0 + k * b0, a1 + k * b1, a2 + k * b2, a3 + k * b3]
}

fn mul4(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    let [a0, a1, a2, a3] = a;
    let [b0, b1, b2, b3] = b;
    [a0 * b0, a1 * b1, a2 * b2, a3 * b3]
}

/// The parameters at which the distance between two parts is least near `xa` and `xb`: Newton's
/// steps for the square of the distance in the four parameters, held to the parts' own, each step
/// solved by conjugate gradients, which leave a direction along which nothing changes (two parallel
/// lines) alone and go downhill where the distance curves down. `None` where the first point has no
/// derivatives.
fn lowered(
    pa: &Part<'_>,
    xa: [f64; 2],
    pb: &Part<'_>,
    xb: [f64; 2],
    moves: &Pose,
    budget: &mut Budget,
) -> Result<Option<[[f64; 2]; 2]>, BodyqError> {
    let (Some([a0, a1]), Some([b0, b1])) = (ends(pa), ends(pb)) else {
        return Ok(None);
    };
    let ends = [a0, a1, b0, b1];
    let read = |[u, v, s, t]: [f64; 4]| {
        let (a, b) = (Jet::of(pa, [u, v])?, Jet::of(pb, [s, t])?.moved(moves));
        Some((a.p - b.p, a, b))
    };
    let held = |x: [f64; 4]| {
        let mut held = x;
        for (x, [lo, hi]) in held.iter_mut().zip(ends) {
            *x = x.clamp(lo, hi);
        }
        held
    };
    let [u, v] = xa;
    let [s, t] = xb;
    let mut x = held([u, v, s, t]);
    let Some(mut now) = read(x) else {
        return Ok(None);
    };
    for _ in 0..STEPS {
        budget.charge(1)?;
        let (r, a, b) = &now;
        let ([au, av], [bs, bt]) = (a.d, b.d);
        let slopes = [au, av, -bs, -bt];
        let g = slopes.map(|c| c.dot(*r));
        // each parameter by the length it moves the point, and not past its end
        let mut size = slopes.map(|c| 1.0 / c.length());
        for (((k, x), g), [lo, hi]) in size.iter_mut().zip(x).zip(g).zip(ends) {
            let out = (x <= lo && g >= 0.0) || (x >= hi && g <= 0.0);
            if out || !k.is_finite() {
                *k = 0.0;
            }
        }
        let bend = |[dd, de, ee]: [Vec3; 3], [x, y]: [f64; 2]| {
            [(dd * x + de * y).dot(*r), (de * x + ee * y).dot(*r)]
        };
        let curved = |y: [f64; 4]| {
            let d = mul4(size, y);
            let [d0, d1, d2, d3] = d;
            let run = au * d0 + av * d1 - bs * d2 - bt * d3;
            let ([h0, h1], [h2, h3]) = (bend(a.dd, [d0, d1]), bend(b.dd, [d2, d3]));
            let h = add4(slopes.map(|c| c.dot(run)), 1.0, [h0, h1, -h2, -h3]);
            mul4(size, h)
        };
        let down = mul4(size, g).map(|g| -g);
        let (mut y, mut left, mut way) = ([0.0; 4], down, down);
        for k in 0..4 {
            let (hw, ll) = (curved(way), dot4(left, left));
            let bent = dot4(way, hw);
            let bends = bent > FLAT * dot4(way, way);
            if !bends {
                if k == 0 {
                    y = down;
                }
                break;
            }
            let step = ll / bent;
            y = add4(y, step, way);
            left = add4(left, -step, hw);
            let next = dot4(left, left);
            if next <= FLAT * dot4(down, down) {
                break;
            }
            way = add4(left, next / ll, way);
        }
        let full = mul4(size, y);
        let before = r.length();
        let got = (0..HALVED).find_map(|k| {
            let to = held(add4(x, 1.0 / f64::from(1_u32 << (2 * k)), full));
            let next = read(to)?;
            (next.0.length() < before).then_some((to, next))
        });
        let Some(got) = got else { break };
        // (near a touch the square grows with the fourth power, where a step goes a third of the
        // way)
        let far = held(add4(x, 3.0, full));
        let (to, next) = match read(far) {
            Some(next) if next.0.length() < got.1.0.length() => (far, next),
            _ => got,
        };
        let gained = before - next.0.length();
        (x, now) = (to, next);
        if gained <= ROUND * (before + moves.rounding()) {
            break;
        }
    }
    let [u, v, s, t] = x;
    Ok(Some([[u, v], [s, t]]))
}

/// The middle of a part.
fn middle<'a>(part: &Part<'a>) -> Option<On<'a>> {
    match part {
        Part::Cell(c) => Some(on_cell(c, c.uv.mid())),
        Part::Piece(e) => {
            let Of::Edge(edge) = e.of else { return None };
            Some(match e.span {
                Some((c, t0, t1)) => on_edge(edge, c, 0.5 * (t0 + t1)),
                None => still(edge, e),
            })
        }
        _ => None,
    }
}

pub(super) fn on_face(face: Face<'_>, uv: Point2, inside: bool) -> On<'_> {
    let s = face.surface();
    let point = s.point(uv);
    let side = if inside {
        Some(UvSide::Inside)
    } else {
        face.contains_uv(uv)
    };
    On {
        at: At::Face(face),
        point,
        x: [uv.x, uv.y],
        off: surface_rounding(s, uv, point),
        real: side == Some(UvSide::Inside),
        close: matches!(side, Some(UvSide::Inside | UvSide::Near)),
    }
}

fn on_cell<'a>(c: &Cell<'a>, uv: Point2) -> On<'a> {
    let mut on = on_face(c.face, uv, c.side == UvSide::Inside);
    if !on.close {
        // (a cell's side lies along the face's edge often, and a hair past it)
        let inward = uv + (c.uv.mid() - uv) * INWARD;
        on.close = c.face.contains_uv(inward) == Some(UvSide::Inside);
    }
    on
}

pub(super) fn on_edge<'a>(edge: Edge<'a>, curve: &'a Curve, t: f64) -> On<'a> {
    let point = curve.point(t);
    On {
        at: At::Edge(edge, curve, t),
        point,
        x: [t, 0.0],
        off: curve_rounding(curve, t, point),
        real: true,
        close: true,
    }
}

fn still<'a>(edge: Edge<'a>, e: &Piece<'a>) -> On<'a> {
    On {
        at: At::Still(edge),
        point: e.bx.mid(),
        x: [0.0; 2],
        off: super::apart::size(&e.bx),
        real: true,
        close: true,
    }
}

/// The point of a part nearest to `p`, as its own body lies: the foot on its surface or curve, held
/// to the part's parameters.
pub(super) fn onto<'a>(
    part: &Part<'a>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<On<'a>>, BodyqError> {
    match part {
        Part::Cell(c) => {
            let (lo, hi, m) = (c.uv.min(), c.uv.max(), c.uv.mid());
            let uv = match c.face.surface() {
                s @ (Surface::Nurbs(_) | Surface::Procedural(_)) => {
                    budget.charge(1)?;
                    s.point_near(p, m, budget, stop)
                        .map_err(|e| BodyqError::of_surface(e, c.face.id()))?
                        .unwrap_or(m)
                }
                _ => surface_foot(c.face, p, budget, stop)?.0,
            };
            // (a foot a whole turn from the cell is on the cell's own turn)
            let held = |x: f64, lo: f64, hi: f64, along: ParamDomain| {
                let x = match along {
                    ParamDomain::Periodic { period, .. } => {
                        x + period * ((0.5 * (lo + hi) - x) / period).round()
                    }
                    _ => x,
                };
                x.clamp(lo, hi)
            };
            let domain = c.face.surface().domain();
            let uv = Point2::new(
                held(uv.x, lo.x, hi.x, domain.u),
                held(uv.y, lo.y, hi.y, domain.v),
            );
            Ok(Some(on_cell(c, uv)))
        }
        Part::Piece(e) => {
            let Of::Edge(edge) = e.of else {
                return Ok(None);
            };
            let Some((curve, t0, t1)) = e.span else {
                return Ok(Some(still(edge, e)));
            };
            let unread = BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Edge(edge.id()),
            });
            let Some(over) = Extent1d::new(t0, t1) else {
                return Ok(Some(on_edge(edge, curve, t0)));
            };
            let foot = match curve {
                Curve::Nurbs(n) if n.degree() > 1 => {
                    budget.charge(1)?;
                    curve
                        .point_near(p, &over, 0.5 * (t0 + t1), budget, stop)
                        .map_err(|e| match e {
                            scx_curve::CurveError::Exhausted(x) => BodyqError::of_budget(x),
                            scx_curve::CurveError::Stopped => BodyqError::Cancelled,
                            _ => unread,
                        })?
                }
                _ => curve_foot(curve, &over, p, unread, budget, stop)?.map(|(t, ..)| t),
            };
            let ends = [t0, t1];
            let t = foot
                .into_iter()
                .chain(ends)
                .map(|t| t.clamp(t0, t1))
                .min_by(|&x, &y| {
                    let d = |t: f64| curve.point(t).distance(p);
                    d(x).total_cmp(&d(y))
                })
                .unwrap_or(t0);
            Ok(Some(on_edge(edge, curve, t)))
        }
        _ => Ok(None),
    }
}
