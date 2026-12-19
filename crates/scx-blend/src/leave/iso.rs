// Written for solidcorex. Apache-2.0.
//! A smooth seam on a NURBS support read as an iso line of the support (row `PF1230`).
//!
//! Where a rail on an earlier round's net (or any NURBS support) reaches the round's G1 seam
//! onto a NURBS face, the face across is tangent to the support along the edge: the square
//! system of [`super::patch`] has a double root there and is undecided, and a NURBS support
//! has no implicit fence ([`super::fence`]). The seam is often the net's own rim, or another
//! line of constant `u` or `v`: the edge's pcurve on the support's face is that iso line.
//! Then the rail's foot crosses the edge where its own parameter crosses the line's value, a
//! one-dimensional root along the rail: `g = u - u0` (or `v - v0`), read from each
//! station's proved box and, for its slope, from the rail's sweep. The proved box holds the
//! exact foot's parameters and the sweep its rate, so the sign change and the strict slope
//! are proofs; the crossing's point is then checked to lie on the edge's own span to its
//! accuracy, as every crossing is ([`super::Leaver::offer`]).
//!
//! Only where the support's parameters are the face's: the face's own NURBS surface, or the
//! exact net of a procedural blend face ([`crate::geom::exact_net`]), whose points are the
//! net's at the same `uv`. An iso line is exact on the support whatever the use's recorded
//! bound (row `PF2075`): that bound is `|S(p(t)) - C(t)|`, the edge's own curve against the
//! pcurve's image, inside the body's resolution, and the crossing read on the line is still
//! held to the edge's span within that bound and the edge's accuracy
//! ([`super::Leaver::offer`]).

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_curve::{AngleAxis, Curve2};
use scx_num::interval::Ivl;
use scx_surface::Surface;

use super::Candidate;

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, where the
/// support `support` is the face's surface in the face's own parameters (module docs);
/// `None` otherwise.
pub(super) fn iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<(usize, f64)> {
    iso_read(body, face, (support, continued), c, iso_of)
}

/// [`iso`], where the pcurve may also be a still angle line ([`iso_or_still_of`]): asked by
/// the NURBS-across undecided pass and the analytic seam pass of [`super::leaves_read`] (row
/// PF4523, the T-4956 round's rail on the ball's net; pt-341ca86fce90dddb needs both). The
/// seam reader keeps the exact lines alone. At the analytic seam pass a still line's crossing
/// at the run's own end is the rail's end, not a leave (pt-302f65e06b019e6a's joint).
pub(super) fn iso_or_still(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<(usize, f64)> {
    iso_read(body, face, (support, continued), c, iso_or_still_of)
}

/// [`iso`] with the pcurve read by `read`.
fn iso_read(
    body: &Brep,
    face: FaceId,
    support: (&Surface, bool),
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, support, c.edge, read)
}

/// The iso line `(axis, value)` that `edge`'s pcurve on `face` is, where the support
/// `support` is the face's surface in the face's own parameters ([`iso`] for an edge, not a
/// candidate): a rail's leave across `edge` then crosses that line of its support (row
/// PF5616, a tangent end's station). `None` otherwise.
pub(crate) fn edge_iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    edge: EdgeId,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, (support, false), edge, iso_of)
}

fn edge_iso_read(
    body: &Brep,
    face: FaceId,
    support: (&Surface, bool),
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    if !same_parameters(body, face, support) {
        return None;
    }
    edge_pcurve_iso(body, face, edge, read)
}

/// Whether the support `support` is `face`'s surface in the face's own parameters; with
/// `continued`, a procedural support is the face's sweep carried past its domain by its
/// definition (`crate::Run::continued`, row `PF5771`), the same parameters over a wider domain.
fn same_parameters(body: &Brep, face: FaceId, (support, continued): (&Surface, bool)) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    match (support, f.surface()) {
        (Surface::Nurbs(net), Surface::Nurbs(own)) => own == net,
        (Surface::Nurbs(net), Surface::Procedural(p)) => p.exact_net().is_some_and(|n| n == &**net),
        // row PF5601: a procedural support read on its own definition (a draft wall with no
        // exact net), the face's own surface: its feet's parameters are the face's
        (Surface::Procedural(s), Surface::Procedural(own)) => continued || s == own,
        _ => false,
    }
}

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, in the
/// face's own parameters, the pcurve read by `read`; `None` where it is none, or where the
/// edge has two uses on the face (a seam).
pub(super) fn pcurve_iso(
    body: &Brep,
    face: FaceId,
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_pcurve_iso(body, face, c.edge, read)
}

fn edge_pcurve_iso(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    let f = body.face(face)?;
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing: listed as such already
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(read(curve)?);
        }
    }
    found
}

/// Row `PF5771`: [`iso`], where the edge's pcurve on `face` is a NURBS curve whose control
/// points hold one parameter to a band, not one value (a fit's rounding: the twisted notch's
/// bottom round, its rail on the screw-symmetric wall a line of constant profile parameter,
/// recorded as a cubic whose points differ in their last bits). The curve lies in its control
/// polygon's hull (positive weights), so on the support the edge lies between the iso lines at
/// the band's ends: the foot crosses the edge only where its parameter is inside the band, and
/// the gauge's sign is decided outside it. The parameter is the one of narrower band; `None`
/// where [`iso`] reads no support in the face's own parameters or the pcurve is no NURBS curve.
pub(super) fn iso_band(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<(usize, Ivl)> {
    if !same_parameters(body, face, (support, continued)) {
        return None;
    }
    let f = body.face(face)?;
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != c.edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing, as [`pcurve_iso`]
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(band_of(curve)?);
        }
    }
    found
}

/// The parameter of `curve`'s control points with the narrower hull, and that hull: a NURBS
/// curve with positive weights lies in it.
fn band_of(curve: &Curve2) -> Option<(usize, Ivl)> {
    let Curve2::Nurbs(n) = curve else {
        return None;
    };
    if n.weights().is_some_and(|w| w.iter().any(|&x| !(x > 0.0))) {
        return None;
    }
    let pts = n.points();
    let hull = |axis: usize| {
        pts.iter()
            .filter_map(|q| q.get(axis).copied())
            .fold(None, |h: Option<Ivl>, x| {
                Some(h.map_or_else(|| Ivl::from(x), |h| h.hull(Ivl::from(x))))
            })
    };
    let (a, b) = (hull(0)?, hull(1)?);
    let pick = if a.hi - a.lo <= b.hi - b.lo {
        (0, a)
    } else {
        (1, b)
    };
    (pick.1.lo.is_finite() && pick.1.hi.is_finite()).then_some(pick)
}

/// The parameter and value that `curve` holds constant, where it is a line of constant `u`
/// or `v` exactly.
pub(crate) fn iso_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            if d.x == 0.0 && d.y != 0.0 {
                Some((0, o.x))
            } else if d.y == 0.0 && d.x != 0.0 {
                Some((1, o.y))
            } else {
                None
            }
        }
        Curve2::Nurbs(n) => {
            let pts = n.points();
            let first = pts.first()?;
            (0..2).find_map(|axis| {
                let at = first.get(axis).copied()?;
                pts.iter()
                    .all(|q| q.get(axis).copied() == Some(at))
                    .then_some((axis, at))
            })
        }
        _ => None,
    }
}

/// [`iso_of`], or a line in angle and height whose height does not move: the other
/// coordinate is `other` exactly over the whole line.
fn iso_or_still_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::AngleLine(l) if l.rate() == 0.0 => match l.axis() {
            AngleAxis::U => Some((1, l.other())),
            AngleAxis::V => Some((0, l.other())),
        },
        _ => iso_of(curve),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};

    #[test]
    fn a_line_of_constant_u_or_v_is_an_iso_line_and_a_slanted_one_is_not() {
        let line = |o: (f64, f64), d: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
        };
        assert_eq!(iso_of(&line((0.25, 3.0), (0.0, -2.0))), Some((0, 0.25)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 0.0))), Some((1, 1.0)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 1e-300))), None);
    }

    /// A circle's pcurve on a surface of revolution, the angle running and the height still,
    /// is the iso line of the height; one whose height moves with the angle is not.
    #[test]
    fn an_angle_line_whose_height_is_still_is_an_iso_line() {
        let arcs = scx_curve::arcs::Arcs::turn(1.0);
        let angle = |axis, rate| {
            Curve2::AngleLine(
                scx_curve::AngleLine2::new(
                    arcs,
                    axis,
                    0.0,
                    scx_num::frame::Sense::Forward,
                    0.75,
                    rate,
                )
                .unwrap(),
            )
        };
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.0)), Some((1, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::V, 0.0)), Some((0, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.5)), None);
        // the exact reading alone keeps it out
        assert_eq!(iso_of(&angle(AngleAxis::U, 0.0)), None);
    }

    /// Row `PF5771`: a cubic whose control points hold `v` within its last bits (the twisted
    /// notch's wall-to-round seam) is read as the band of `v` they span; a slanted one reads
    /// the narrower hull.
    #[test]
    fn a_nearly_iso_cubic_reads_the_band_of_its_control_points() {
        let knots =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = |pts: Vec<[f64; 2]>| {
            Curve2::Nurbs(std::sync::Arc::new(
                scx_nurbs::NurbsCurve::new(knots.clone(), pts, None).unwrap(),
            ))
        };
        let v = 0.136_452_356_050_144_33;
        let near = cubic(vec![
            [0.0, v],
            [0.1, v - 6e-17],
            [0.2, v - 8e-16],
            [0.27, v],
        ]);
        assert_eq!(iso_of(&near), None);
        let (axis, band) = band_of(&near).unwrap();
        assert_eq!(axis, 1);
        assert_eq!((band.lo, band.hi), (v - 8e-16, v));
        let slanted = cubic(vec![[0.0, 0.0], [0.1, 0.4], [0.2, 0.8], [0.3, 1.2]]);
        assert_eq!(band_of(&slanted).map(|(a, _)| a), Some(0));
    }
}
