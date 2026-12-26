// Written for solidcorex. Apache-2.0.
//! Straight extrusions in the case lab (PF7661): a profile pulled straight up, and the outline
//! of a body's flat face pulled up from it, as SolidCraft's Extrude builds a sketch and a
//! sketch the face's edges were projected into.
//!
//! - `extruded(frame, profile, height)`: the profile in the frame's `x, y` plane pulled along
//!   its z. The neighbouring cubics of one fitted spline are named one curve.
//! - `bezier_loop([[x, y], ...])` in the profile's place: the outline is one Bezier curve by its
//!   control points, of degree 3 or more, that comes back to its start, the last point being the
//!   first again (PF9589). Its ends may meet at a corner, so ONE wall lies on both sides of the
//!   corner's upright edge, which no other profile draws. `bezier_loop(points, [t, ...])` cuts the
//!   same curve at the parameters `t`, rising between 0 and 1, into curves and walls of their own.
//! - `raised(shape, point, normal, height)`: the one plane face of `shape` in the plane through
//!   `point` square to `normal`, its outline read back from the body's edges
//!   ([`outline`]) and pulled `height` along `normal`. The spans of one edge are named one curve.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | both | `scx_make::extrude_arcs_joined` of the drawn region (`Region::drawn`), `joins` between the spans of one curve | `sweep::extrude` of the curves, each spline's spans one curve by `sweep::join_profile_pieces`, capped |
//!
//! Both kernels get the pieces from the same code: the pin's body is opened into scx to read
//! its outline.

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_make::Span;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_planar::{Region, Seg2, Segment, SketchImage};
use scx_surface::Surface;

use crate::case::Place;
use crate::run::{NotMade, frame};
use crate::taper::{Piece, Profile, segment};

/// The most control points and the largest coordinate an edge's image may have.
const IMAGE_LIMITS: (usize, f64) = (100_000, 1e6);

/// What a straight extrusion pulls up.
#[derive(Debug, Clone, PartialEq)]
pub enum Drawn {
    /// A profile, the tapered extrusion's too.
    Profile(Profile),
    /// One Bezier curve that comes back to its start (module docs), by its control points.
    BezierLoop(BezierLoop),
}

/// A Bezier curve whose last control point is its first again, cut into curves at parameters.
#[derive(Debug, Clone, PartialEq)]
pub struct BezierLoop {
    control: Vec<[f64; 2]>,
    cuts: Vec<f64>,
}

impl BezierLoop {
    /// The loop of `control` cut at `cuts`; `None` for a degree below 3 or above the most a
    /// profile's curve has ([`scx_profile::MAX_BEZIER_DEGREE`]), a last point that is not the first, numbers that are not finite, or cuts that do not rise between 0 and 1.
    #[must_use]
    pub fn new(control: Vec<[f64; 2]>, cuts: Vec<f64>) -> Option<Self> {
        let sound = (4..=scx_profile::MAX_BEZIER_CTRL).contains(&control.len())
            && control.first() == control.last()
            && control.iter().flatten().all(|x| x.is_finite())
            && cuts.iter().all(|t| *t > 0.0 && *t < 1.0)
            && cuts.windows(2).all(|w| matches!(w, [a, b] if a < b));
        sound.then_some(Self { control, cuts })
    }

    /// The control points, the first again at the end.
    #[must_use]
    pub fn control(&self) -> &[[f64; 2]] {
        &self.control
    }

    /// The curves between the cuts, in order, each by its control points.
    #[must_use]
    pub fn curves(&self) -> Vec<Vec<[f64; 2]>> {
        let mut out = Vec::new();
        let (mut rest, mut from) = (self.control.clone(), 0.0);
        for &t in &self.cuts {
            let (before, after) = halves(rest, (t - from) / (1.0 - from));
            out.push(before);
            (rest, from) = (after, t);
        }
        out.push(rest);
        out
    }
}

/// The Bezier curve `row` cut at `t` (de Casteljau): the control points before and after.
fn halves(mut row: Vec<[f64; 2]>, t: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
    let (mut before, mut after) = (Vec::new(), Vec::new());
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        before.push(first);
        after.push(last);
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(a, b)| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
            .collect();
    }
    after.reverse();
    (before, after)
}

/// A profile pulled straight up (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Extruded {
    /// The frame: the profile in its `x, y` plane, pulled along its z.
    pub at: Place,
    /// The profile.
    pub profile: Drawn,
    /// The height.
    pub height: f64,
}

/// The outline of a body's flat face pulled up from it (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Raised {
    /// The body whose face it is.
    pub body: usize,
    /// A point of the face's plane.
    pub point: [f64; 3],
    /// The plane's normal, the way the outline is pulled.
    pub normal: [f64; 3],
    /// The height.
    pub height: f64,
}

/// One piece of an outline's curve.
#[derive(Debug, Clone, PartialEq)]
pub enum Stretch {
    /// A profile's piece.
    Piece(Piece),
    /// A polynomial Bezier by its control points: a span of the pin's contact lines, which are of
    /// degree 5, or a [`BezierLoop`].
    Bezier(Vec<[f64; 2]>),
}

impl Stretch {
    /// The stretch run the other way.
    #[must_use]
    fn reversed(self) -> Self {
        match self {
            Self::Piece(p) => Self::Piece(p.reversed()),
            Self::Bezier(mut c) => {
                c.reverse();
                Self::Bezier(c)
            }
        }
    }

    /// The stretch as an scx segment; `None` for a degree scx has none for.
    fn segment(&self) -> Option<Segment> {
        match self {
            Self::Piece(p) => segment(*p),
            Self::Bezier(c) => match *c.as_slice() {
                [start, c1, c2, end] => segment(Piece::Cubic { start, c1, c2, end }),
                ref c => {
                    let c: Vec<Point2> = c.iter().map(|q| Point2::new(q[0], q[1])).collect();
                    Segment::bezier(&c)
                }
            },
        }
    }
}

/// An outline to pull: the frame it lies in and its curves in order, each its pieces end to end.
#[derive(Debug, Clone, PartialEq)]
pub struct Outline {
    /// The frame.
    pub frame: Frame,
    /// The curves, each the pieces of one spline or one line or arc.
    pub curves: Vec<Vec<Stretch>>,
}

impl Extruded {
    /// The profile as curves: neighbouring cubics are one spline's. `None` for a degenerate frame
    /// or a profile that makes no region.
    #[must_use]
    pub fn outline(&self) -> Option<Outline> {
        let profile = match &self.profile {
            Drawn::Profile(p) => p,
            Drawn::BezierLoop(b) => {
                return Some(Outline {
                    frame: frame(&self.at)?,
                    curves: (b.curves().into_iter())
                        .map(|c| vec![Stretch::Bezier(c)])
                        .collect(),
                });
            }
        };
        let mut curves: Vec<Vec<Stretch>> = Vec::new();
        for piece in profile.pieces()? {
            let cubic = |p: &Stretch| matches!(p, Stretch::Piece(Piece::Cubic { .. }));
            let piece = Stretch::Piece(piece);
            match curves.last_mut() {
                Some(c) if cubic(&piece) && c.last().is_some_and(cubic) => c.push(piece),
                _ => curves.push(vec![piece]),
            }
        }
        Some(Outline {
            frame: frame(&self.at)?,
            curves,
        })
    }
}

/// The outline of `body`'s one plane face in `r`'s plane, a curve an edge.
///
/// # Errors
///
/// `lab_no_flat_face` for none or several, or one with holes; `lab_outline_unread` for an edge that is
/// no line and no plain spline of degree 3 or more in the plane, or a degenerate plane.
pub fn outline(body: &Brep, r: &Raised, cx: &mut Cx<'_>) -> Result<Outline, &'static str> {
    const UNREAD: &str = "lab_outline_unread";
    let face = flat_face(body, r).ok_or("lab_no_flat_face")?;
    let ([ox, oy, oz], [x, y, z]) = (r.point, r.normal);
    let up = Vec3::new(x, y, z);
    // any direction off the normal; the same on both kernels
    let hint = if x.abs() <= 0.5 * up.length() {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(Point3::new(ox, oy, oz), up, hint).ok_or(UNREAD)?;
    let face = body.face(face).ok_or(UNREAD)?;
    let mut loops = face.loops();
    let (Some(l), None) = (loops.next(), loops.next()) else {
        return Err("lab_no_flat_face");
    };
    let mut curves = Vec::new();
    for u in l.uses() {
        let (points, far) = IMAGE_LIMITS;
        let images = scx_bodyq::projected_edge(body, u.edge().id(), &frame, points, far, cx)
            .map_err(|_| UNREAD)?
            .ok_or(UNREAD)?;
        let mut pieces = Vec::new();
        for image in &images {
            pieces.extend(pieces_of(image).ok_or(UNREAD)?);
        }
        if u.sense() == Sense::Reversed {
            pieces = pieces.into_iter().rev().map(Stretch::reversed).collect();
        }
        curves.push(pieces);
    }
    Ok(Outline { frame, curves })
}

/// The one plane face of `body` in `r`'s plane.
fn flat_face(body: &Brep, r: &Raised) -> Option<FaceId> {
    let mut on = body.faces().filter(|f| match f.surface() {
        Surface::Plane(p) => crate::case::same_plane(
            p.frame().origin().to_array(),
            p.frame().z().as_vec().to_array(),
            r.point,
            r.normal,
        ),
        Surface::Nurbs(n) => crate::case::net_in_plane(n.points().points(), r.point, r.normal),
        _ => false,
    });
    let one = on.next()?.id();
    on.next().is_none().then_some(one)
}

/// An edge's image as stretches: a line, or a plain spline's Bezier spans.
fn pieces_of(image: &SketchImage) -> Option<Vec<Stretch>> {
    let xy = |q: &Point2| [q.x, q.y];
    match image {
        SketchImage::Line(a, b) | SketchImage::Segment(Seg2::Line { a, b }) => {
            Some(vec![Stretch::Piece(Piece::Line {
                start: xy(a),
                end: xy(b),
            })])
        }
        SketchImage::Segment(Seg2::Cubic { p0, p1, p2, p3 }) => {
            Some(vec![span_of([p0, p1, p2, p3].map(xy).as_slice())?])
        }
        SketchImage::Spline { curve, .. } if curve.weights().is_none() => bezier_spans(curve)?
            .iter()
            .map(|span| span_of(&span.iter().map(|&(q, _)| q).collect::<Vec<_>>()))
            .collect(),
        _ => None,
    }
}

/// The Bezier of `controls`, `None` below degree 3.
fn span_of(controls: &[[f64; 2]]) -> Option<Stretch> {
    match *controls {
        [start, c1, c2, end] => Some(Stretch::Piece(Piece::Cubic { start, c1, c2, end })),
        [_, _, _, _, _, ..] => Some(Stretch::Bezier(controls.to_vec())),
        _ => None,
    }
}

/// `o` pulled `height` up on scx, as SolidCraft's adapter asks it. A failure is node `node`'s.
///
/// # Errors
///
/// The region's and the extrusion's errors, by name.
pub fn build(o: &Outline, height: f64, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let segments = o
        .curves
        .iter()
        .flatten()
        .map(Stretch::segment)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| named("unsupported", "lab_outline_degree"))?;
    let drawn = Region::drawn(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    let span = Span::new(Length::ZERO, Length::from_mm(height));
    let as_given = drawn.region().outer().sources().given_len() == count(o);
    if drawn.lobes().is_empty() && !as_given && o.curves.iter().all(|c| c.len() == 1) {
        // a curve that turns more than half a turn is halved in the region: one wall again
        return scx_make::extrude_drawn(&drawn, &o.frame, span, cx)
            .map(|m| m.body)
            .map_err(|e| named(e.kind().name(), e.name()));
    }
    if !drawn.lobes().is_empty() || !as_given {
        return Err(named("unsupported", "lab_outline_not_as_given"));
    }
    // a later span goes on the one before it; a curve closed on itself goes on its last
    let joins: Vec<bool> = o
        .curves
        .iter()
        .flat_map(|c| (0..c.len()).map(|k| k > 0 || (o.curves.len() == 1 && c.len() > 1)))
        .collect();
    scx_make::extrude_arcs_joined(drawn.region(), &[joins], &o.frame, span, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

/// How many pieces `o` has.
fn count(o: &Outline) -> usize {
    o.curves.iter().map(Vec::len).sum()
}
