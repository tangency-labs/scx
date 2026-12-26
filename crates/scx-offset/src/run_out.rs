// Written for solidcorex. Apache-2.0.
//! Whether a face smooth with a moved one goes out past the moved face's surface as it stands
//! ([`runs_out`], row `PF8493`): what a smooth edge does not tell ([`crate::passed`]).

use std::collections::VecDeque;
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::{Brep, CellSides, Face, FaceId, UvSide};
use scx_local::{beyond_surface, outward_normal};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{BezierPatch, Surface};

/// The most pieces of a face enclosed before the answer is [`RunsOut::Unseen`], as many as
/// [`beyond_surface`] proves a quadric over.
const PIECES: usize = scx_local::BEYOND_PIECES;

/// Where a face lies against a moved face's surface as it stands, away from its material by
/// more than the body's resolution or not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RunsOut {
    /// A point of the face is proved past the surface: the face bends as a fillet does, and
    /// what it leads to is material that stands out of the moved face.
    Yes,
    /// Every point of the face is proved not past it.
    No,
    /// Neither: no point read is past it, and some piece is not enclosed.
    Unseen,
}

/// The moved face's surface as it stands, its side away from the material and the tolerance.
struct Old<'a> {
    surface: &'a Surface,
    at: Vec3,
    outward: Vec3,
    tolerance: f64,
}

/// One rectangle of a face's uv, with the Bézier piece over it where its surface has them.
struct Piece {
    uv: Extent2d,
    net: Option<BezierPatch>,
    /// The way it is halved next.
    along_u: bool,
}

impl Old<'_> {
    /// Whether `p` is proved past the surface.
    fn is_past(&self, p: Point3) -> bool {
        Extent3d::from_point(p).is_some_and(|b| {
            beyond_surface(self.surface, self.at, self.outward, &b, self.tolerance)
        })
    }

    /// Whether all of `piece` of `surface`, its net within `off` of it, is proved not past: over
    /// a plane by its heights, against a cylinder by its distances from the axis (a net's
    /// alone). Never proved against any other surface.
    fn holds_back(&self, surface: &Surface, piece: &Piece, off: f64) -> bool {
        let out = match self.surface {
            Surface::Plane(p) => {
                let (n, o) = (p.frame().z().as_vec(), p.frame().origin().to_vec());
                let range = match &piece.net {
                    Some(b) => b.hull().map(|h| h.range_along(n)),
                    None => surface.range_along(n, piece.uv),
                };
                let from = [(n.x, o.x), (n.y, o.y), (n.z, o.z)]
                    .into_iter()
                    .fold(Ivl::from(0.0), |sum, (a, b)| {
                        sum + Ivl::from(a) * Ivl::from(b)
                    });
                range.map(|r| (r - from, n.dot(self.outward)))
            }
            Surface::Cylinder(c) => {
                let f = c.frame();
                let from_axis = self.at - f.origin().to_vec();
                let (x, y) = (f.x().as_vec(), f.y().as_vec());
                let radial = x * from_axis.dot(x) + y * from_axis.dot(y);
                piece
                    .net
                    .as_ref()
                    .and_then(|b| b.radius_range(f.origin(), x, y))
                    .map(|r| (r - Ivl::from(c.radius().mm()), radial.dot(self.outward)))
            }
            _ => None,
        };
        out.is_some_and(|(past, side)| {
            let most = past + Ivl::new(-off, off);
            (side > 0.0 && most.hi <= self.tolerance) || (side < 0.0 && most.lo >= -self.tolerance)
        })
    }

    /// [`runs_out`] of `face`, against at most `most` pieces.
    fn read(
        &self,
        face: Face<'_>,
        most: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RunsOut, BodyqError> {
        // The ends and middles of its edges are points of the face: a fillet's far rail is
        // past, and is seen here.
        if face.uses().any(|u| {
            self.is_past(u.start().point()) || u.edge().middle().is_some_and(|p| self.is_past(p))
        }) {
            return Ok(RunsOut::Yes);
        }
        // The uv box is cut at an open end of a net, which a face with a recorded bound may pass.
        let Some(uv) = face.net_reach().or_else(|| face.uv_cover()) else {
            return Ok(RunsOut::Unseen);
        };
        self.over(
            face.surface(),
            uv,
            &mut face.cell_sides(),
            most,
            budget,
            stop,
        )
    }

    /// [`Old::read`] of the region `trim` of `surface`, all of it in `uv`.
    fn over(
        &self,
        surface: &Surface,
        uv: Extent2d,
        trim: &mut impl Trim,
        most: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RunsOut, BodyqError> {
        let Some((mut left, off)) = pieces(surface, uv) else {
            return Ok(RunsOut::Unseen);
        };
        let mut tried = 0;
        while let Some(next) = left.pop_front() {
            tried += 1;
            if tried > most {
                return Ok(RunsOut::Unseen);
            }
            stop.check()?;
            budget.charge(1)?;
            if self.holds_back(surface, &next, off) || trim.cell(next.uv) == Some(UvSide::Outside) {
                continue;
            }
            let mid = next.uv.mid();
            if self.is_past(surface.point(mid)) && trim.point(mid) == Some(UvSide::Inside) {
                return Ok(RunsOut::Yes);
            }
            let Some(halves) = next.halves() else {
                return Ok(RunsOut::Unseen);
            };
            left.extend(halves);
        }
        Ok(RunsOut::No)
    }
}

/// The region of its surface a face is trimmed to.
trait Trim {
    /// The side a whole cell is on, where it is proved on one.
    fn cell(&mut self, cell: Extent2d) -> Option<UvSide>;
    /// The side a point is on.
    fn point(&mut self, p: Point2) -> Option<UvSide>;
}

impl Trim for CellSides<'_> {
    fn cell(&mut self, cell: Extent2d) -> Option<UvSide> {
        self.side_of(cell)
    }

    fn point(&mut self, p: Point2) -> Option<UvSide> {
        self.side_of_point(p)
    }
}

/// All of `surface` over `uv` (a face's [`Face::net_reach`] or [`Face::uv_cover`]) in pieces, and
/// how far their nets are at most from it; `None` where its net has no certified pieces.
///
/// A net's Bézier pieces cover its domain alone. Where the face goes on past the end of an open
/// direction they are the pieces of the net's exact continuation, which is what the surface is
/// there ([`NurbsSurface::extended_within`]). Where it passes the cut of a closed one, or a
/// definition's net, it is one piece with no net, enclosed by the surface's own range
/// ([`Surface::range_along`], which takes the whole periods off).
///
/// [`NurbsSurface::extended_within`]: scx_nurbs_surface::NurbsSurface::extended_within
fn pieces(surface: &Surface, uv: Extent2d) -> Option<(VecDeque<Piece>, f64)> {
    let whole = || {
        VecDeque::from([Piece {
            uv,
            net: None,
            along_u: true,
        }])
    };
    let of = |s: &Surface| -> Option<VecDeque<Piece>> {
        // A patch that only touches the box holds no more of the face than its neighbour
        // inside it does.
        let out: VecDeque<_> = s
            .bezier_patches_over(&uv)?
            .iter()
            .filter_map(|b| b.clipped(&uv))
            .map(|b| {
                Some(Piece {
                    uv: b.uv()?,
                    net: Some(b),
                    along_u: true,
                })
            })
            .collect::<Option<_>>()?;
        (!out.is_empty()).then_some(out)
    };
    let net = match surface {
        Surface::Nurbs(n) => &**n,
        Surface::Procedural(p) => p.net(),
        _ => return Some((whole(), 0.0)),
    };
    let have = net.domain();
    if uv.is_contained_by(&have, 0.0) {
        return Some((of(surface)?, 0.0));
    }
    let Surface::Nurbs(n) = surface else {
        return Some((whole(), 0.0));
    };
    let domain = surface.domain();
    let past_cut = |d: ParamDomain, have: Extent1d, want: Extent1d| {
        matches!(d, ParamDomain::Periodic { .. })
            && (want.min() < have.min() || want.max() > have.max())
    };
    if past_cut(domain.u, have.x_interval(), uv.x_interval())
        || past_cut(domain.v, have.y_interval(), uv.y_interval())
    {
        return Some((whole(), 0.0));
    }
    // No continuation is made where a weight would vanish: nothing is then proved of it here.
    let Ok((longer, Some(off))) = n.extended_within(uv) else {
        return Some((whole(), 0.0));
    };
    Some((of(&Surface::Nurbs(Arc::new(longer)))?, off))
}

impl Piece {
    /// The two halves, across `u` and `v` in turn; `None` where it is too narrow to halve.
    fn halves(&self) -> Option<[Self; 2]> {
        let (lo, hi, mid) = (self.uv.min(), self.uv.max(), self.uv.mid());
        let half = |a: Point2, b: Point2, net| {
            Some(Self {
                uv: Extent2d::from_bounds(a.x, a.y, b.x, b.y)?,
                net,
                along_u: !self.along_u,
            })
        };
        let (a, b) = if self.along_u {
            (Point2::new(mid.x, hi.y), Point2::new(mid.x, lo.y))
        } else {
            (Point2::new(hi.x, mid.y), Point2::new(lo.x, mid.y))
        };
        if a == hi || b == lo {
            return None;
        }
        if let Some(net) = &self.net {
            let (first, second) = net.halves(self.along_u);
            // Each half's rectangle is the net's own, which its hull holds.
            let of = |net: BezierPatch| {
                let uv = net.uv()?;
                half(uv.min(), uv.max(), Some(net))
            };
            return Some([of(first)?, of(second)?]);
        }
        Some([half(lo, a, None)?, half(b, hi, None)?])
    }
}

/// Whether face `f`, smooth with the moved face `moved`, goes out past `moved`'s surface as it
/// stands, to the side away from its material. The ends and middles of its edges are read
/// first; then the face is enclosed piece by piece, the pieces off its trimmed region left out,
/// each piece not proved behind the surface read at its middle, where that is inside the
/// region, and halved.
///
/// # Errors
///
/// [`BodyqError::Cancelled`] for `stop`, [`BodyqError::Exhausted`] where `budget` runs out: a
/// unit is charged a piece.
pub(crate) fn runs_out(
    body: &Brep,
    moved: FaceId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RunsOut, BodyqError> {
    let (Some(wall), Some(face)) = (body.face(moved), body.face(f)) else {
        return Ok(RunsOut::Unseen);
    };
    let Some((at, outward)) = outward_normal(body, moved) else {
        return Ok(RunsOut::Unseen);
    };
    let old = Old {
        surface: wall.surface(),
        at,
        outward,
        tolerance: body.resolution().zone().mm(),
    };
    old.read(face, PIECES, budget, stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Proofs};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Cylinder;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
        let d = Document::default();
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    }

    /// The face of `b` on the plane `x = 20`, or on `z = 10`.
    fn on_plane(b: &Brep, n: Vec3, h: f64) -> FaceId {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if {
                    p.frame().z().as_vec().dot(n).abs() > 0.99
                        && (p.frame().origin().to_vec().dot(n) - h).abs() < 1e-9
                })
            })
            .unwrap()
            .id()
    }

    /// `b` with face `f` on `net`.
    fn onto(b: &Brep, f: FaceId, net: Surface) -> Brep {
        let d = Document::default();
        let mut draft = b.edit();
        draft.face_mut(f).unwrap().surface = net;
        draft
            .write_pcurves_fitting(f, &d, Proofs::Prove, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        draft.finish(&d).unwrap().0
    }

    /// The side `x = 20` of a block 20 x 20 x 10 on a net that is flat along the side's edges
    /// and swells out by `peak` at its middle, `16 t^2 (1 - t)^2` of it each way; with `window`
    /// a pocket opens in it from a twentieth to nineteen twentieths each way, past which the
    /// net is under `0.0361 peak` out.
    fn swollen(peak: f64, window: bool) -> (Brep, FaceId) {
        let mut b = block([0., 0., 0.], [20., 20., 10.]);
        if window {
            let d = Document::default();
            let tool = block([18., 1., 0.5], [4., 18., 9.]);
            b = boolean(&b, &tool, BooleanOp::Subtract, &mut PlainCx::new().cx(&d))
                .unwrap()
                .body;
        }
        let f = on_plane(&b, Vec3::X, 20.);
        let knots = || KnotVector::new(4, vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();
        let points = (0..5)
            .flat_map(|i| (0..5).map(move |j| (i, j)))
            .map(|(i, j)| {
                let out = if (i, j) == (2, 2) {
                    peak / 0.140_625
                } else {
                    0.
                };
                [20. + out, 5. * f64::from(i), 2.5 * f64::from(j)]
            })
            .collect();
        let net =
            NurbsSurface::new(knots(), knots(), Net::new(5, 5, points).unwrap(), None).unwrap();
        (onto(&b, f, Surface::Nurbs(Arc::new(net))), f)
    }

    fn read(old: &Old<'_>, b: &Brep, f: FaceId, most: usize) -> RunsOut {
        let face = b.face(f).unwrap();
        old.read(face, most, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// A swelling no edge of the face shows is found where the face has it, and is nothing to
    /// a face whose trim leaves it out: the middle of the surface is then in the pocket.
    #[test]
    fn a_swelling_counts_only_inside_the_trim() {
        let plain = block([0., 0., 0.], [20., 20., 10.]);
        let tolerance = plain.resolution().zone().mm();
        let side = plain.face(on_plane(&plain, Vec3::X, 20.)).unwrap();
        let old = Old {
            surface: side.surface(),
            at: Vec3::new(20., 10., 5.),
            outward: Vec3::X,
            tolerance,
        };
        let (whole, f) = swollen(10. * tolerance, false);
        assert_eq!(read(&old, &whole, f, PIECES), RunsOut::Yes);
        let (trimmed, f) = swollen(10. * tolerance, true);
        assert!(
            old.is_past(
                trimmed
                    .face(f)
                    .unwrap()
                    .surface()
                    .point(Point2::new(0.5, 0.5))
            )
        );
        assert_eq!(read(&old, &trimmed, f, PIECES), RunsOut::No);
        // Stopped short, it says so.
        assert_eq!(read(&old, &trimmed, f, 1), RunsOut::Unseen);
        // Swollen the other way, into the material, it is behind.
        let (inward, f) = swollen(-10. * tolerance, false);
        assert_eq!(read(&old, &inward, f, PIECES), RunsOut::No);
    }

    /// Against a cylinder a net is enclosed by its distances from the axis, on either side; a
    /// plane is not, and what is not seen is not called proved.
    #[test]
    fn a_net_is_enclosed_against_a_cylinder() {
        let b = block([0., 0., 0.], [20., 20., 10.]);
        let top = on_plane(&b, Vec3::Z, 10.);
        let face = b.face(top).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        let on_net = onto(&b, top, Surface::Nurbs(Arc::new(net)));
        let told = |b: &Brep, x: f64, r: f64, out: f64| {
            let axis = Frame::new(Point3::new(x, 10., 0.), Vec3::Z, Vec3::X).unwrap();
            let surface = Surface::Cylinder(Cylinder::new(axis, mm(r), Sense::Forward).unwrap());
            let old = Old {
                surface: &surface,
                at: Vec3::new(x + r, 10., 0.),
                outward: Vec3::X * out,
                tolerance: b.resolution().zone().mm(),
            };
            read(&old, b, top, PIECES)
        };
        // The top's corners are 14.142 from its middle.
        assert_eq!(told(&on_net, 10., 14.2, 1.), RunsOut::No);
        assert_eq!(told(&on_net, 10., 14.1, 1.), RunsOut::Yes);
        assert_eq!(told(&b, 10., 14.2, 1.), RunsOut::Unseen);
        // A bore beside it, and one its middle is in.
        assert_eq!(told(&on_net, -10., 5., -1.), RunsOut::No);
        assert_eq!(told(&on_net, 10., 5., -1.), RunsOut::Yes);
    }

    /// A region that is all of a rectangle.
    impl Trim for Extent2d {
        fn cell(&mut self, _: Extent2d) -> Option<UvSide> {
            None
        }

        fn point(&mut self, p: Point2) -> Option<UvSide> {
            self.contains_point(p, 0.0).then_some(UvSide::Inside)
        }
    }

    /// A region past the end of its net. The net is one patch over the unit square,
    /// `z = 0.1 u^2 (u - 1)(2 - u) 4 v (1 - v)`, level or below all over it; the region runs to
    /// u = 2, level at every edge, and stands 0.05625 out at (1.5, 0.5), on the continuation.
    /// Cut at the net's end it is behind, and so is a level net's region that runs past.
    ///
    /// Read on the region, not on a face: a finished body has no pcurve so far past a net's end
    /// (`GeometryCause::OutsideDomain`).
    #[test]
    fn a_region_past_the_end_of_its_net_is_read_on_the_continuation() {
        let level = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let old = Old {
            surface: &level,
            at: Vec3::new(0.5, 0.5, 0.),
            outward: Vec3::Z,
            tolerance: 1e-6,
        };
        let told = |length: f64, heights: [f64; 5]| {
            let points = heights
                .iter()
                .zip([0., 0.25, 0.5, 0.75, 1.])
                .flat_map(|(&h, x)| [[x, 0., 0.], [x, 0.5, 2. * h], [x, 1., 0.]])
                .collect();
            let net = NurbsSurface::new(
                KnotVector::new(4, [[0.; 5], [1.; 5]].concat()).unwrap(),
                KnotVector::new(2, [[0.; 3], [1.; 3]].concat()).unwrap(),
                Net::new(5, 3, points).unwrap(),
                None,
            )
            .unwrap();
            let surface = Surface::Nurbs(Arc::new(net));
            let uv = Extent2d::from_bounds(0., 0., length, 1.).unwrap();
            let out = old.over(
                &surface,
                uv,
                &mut uv.clone(),
                PIECES,
                &mut Budget::new(10_000),
                &Stop::new(),
            );
            (out.unwrap(), surface.point(Point2::new(1.5, 0.5)).z)
        };
        let lobe = [0., 0., -0.1 / 3., -0.025, 0.];
        let (out, z) = told(2., lobe);
        assert_eq!(out, RunsOut::Yes);
        assert!((z - 0.05625).abs() < 1e-12, "{z}");
        assert_eq!(told(1., lobe).0, RunsOut::No);
        assert_eq!(told(2., [0.; 5]), (RunsOut::No, 0.));
    }

    /// Half a rod r 10 on a closed net, the net's cut down its middle: the face runs past the
    /// cut, and all of it is enclosed. It reaches x = 10.
    #[test]
    fn a_face_past_the_cut_of_its_net_is_read_on_both_sides() {
        let d = Document::default();
        let rod = scx_make::cylinder(&Frame::WORLD, mm(10.), mm(5.), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let tool = block([-30., -20., -5.], [30., 40., 20.]);
        let half = boolean(&rod, &tool, BooleanOp::Subtract, &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let round = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let net = round.surface().to_nurbs(&round.uv_box().unwrap()).unwrap();
        let net = net.with_period(scx_nurbs_surface::ParamAxis::U).unwrap();
        let domain = net.domain();
        let f = half
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let b = onto(&half, f, Surface::Nurbs(Arc::new(net)));
        let cover = b.face(f).unwrap().uv_cover().unwrap();
        assert!(
            !cover.is_contained_by(&domain, 1e-3),
            "{cover:?} {domain:?}"
        );
        let told = |x: f64| {
            let at = Frame::new(Point3::new(x, 0., 0.), Vec3::X, Vec3::Y).unwrap();
            let wall = Surface::Plane(scx_surface::Plane::new(at));
            let old = Old {
                surface: &wall,
                at: Vec3::new(x, 0., 0.),
                outward: Vec3::X,
                tolerance: b.resolution().zone().mm(),
            };
            read(&old, &b, f, PIECES)
        };
        assert_eq!(told(10.1), RunsOut::No);
        assert_eq!(told(9.9), RunsOut::Yes);
        assert_ne!(told(10.), RunsOut::Yes);
    }
}
