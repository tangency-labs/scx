// Written for solidcorex. Apache-2.0.
//! Whether an extension runs back through the face it continues ([`runs_back`]; the pin's
//! `runs_back_through_nothing`, SolidCraft #34464).
//!
//! The grown face is one face on one surface, so no pair of faces of the sheet shows it: the
//! surface is asked whether it comes back to one place at two parameters, one of them in the
//! extension. The box of the grown face's parameters is cut into cells, the old face's own box a
//! cell where the face is its surface's whole box, each cut in 8 round a surface that closes on
//! itself, and each pair of cells is
//!
//! - **left out**, where both are the old face (as it was), or either is off the grown face;
//! - **clear**, where their images are apart, or, for two cells that touch, where the surface is
//!   one to one over the box holding both ([`scx_surface::one_to_one`]). That box is what keeps
//!   the edge the extension leaves the face along out of the question: next to it the two are
//!   proved one sheet, over as much of either as the proof reaches;
//! - **searched for a crossing** ([`scx_surface::itself`]), where they do not touch and their boxes are
//!   not apart: one place of the surface at two parameters, proved to be there (Krawczyk's test on
//!   the surface itself, not on a piece cut out of it), both of them inside the grown face and one
//!   of them outside the old one. That is [`ExtendRefusal::RunsBack`], however near the crossing
//!   lies to a trim: the room asked round each parameter is a guard in the parameters, no distance
//!   in space;
//! - cut, else. Two cells that do not touch are clear where their boxes are more than the
//!   resolution apart, or apart and the surface one to one over the box holding both (either side
//!   of a thin cell): a search that finds nothing proves nothing.
//!
//! The pin splits the extension off, imprints each piece on the old face and reads points along
//! what they share, dropping those within a thousandth of the face's least side of its edges;
//! where its kernel can do neither, it reads a grid of 17 by 17. Nothing is dropped here.
//!
//! What is left undecided (a surface that comes back to touch itself or its edge, one too bent or
//! too near itself for the most pieces read) is no crossing found and none ruled out: Prove
//! refuses by name ([`ExtendUnsupported::RunBackUndecided`]); any other mode builds the sheet,
//! which owes [`Owed::RunsBack`] and warns (the pin's `ExtendNote::SelfCrossingUnchecked`).
//!
//! A plane, a cylinder, a cone, a sphere or a ring torus never passes through itself, and an
//! extension that is still on one is not asked.

use std::sync::Arc;

use scx_brep::{Brep, CellSides, Entity, FaceId, UseGeom, UvSide};
use scx_curve::{AngleAxis, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_surface::itself::{Itself, ItselfError, Parts, Verdict};
use scx_surface::one_to_one::less;
use scx_surface::{Definition, Surface};

use super::{BTreeSet, Cx, ExtendRefusal, ExtendUnsupported, LocalError, absent, net_view};

/// Refuses `made`, `sheet` with its faces `faces` grown, where one of them runs back through
/// itself (module docs).
pub(super) fn runs_back(
    sheet: &Brep,
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    proofs: Proofs,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let mut budget = cx.budget();
    for &f in faces {
        let was = sheet.face(f).ok_or_else(|| absent(f.into()))?;
        let now = made.face(f).ok_or_else(|| absent(f.into()))?;
        if never_meets_itself(now.surface()) {
            continue;
        }
        let verdict = match Grown::of(was, now) {
            Some(g) => g.verdict(cx.doc.resolution(), &mut budget, cx.stop)?,
            None => Verdict::Undecided,
        };
        match (verdict, proofs) {
            (Verdict::Clear, _) => {}
            (Verdict::Crosses, _) => return Err(ExtendRefusal::RunsBack(f).into()),
            (Verdict::Undecided, Proofs::Prove) => {
                return Err(ExtendUnsupported::RunBackUndecided(f).into());
            }
            (Verdict::Undecided, _) => cx.scratch.owe(Owed::RunsBack, Some(Entity::Face(f))),
        }
    }
    Ok(())
}

/// Whether `s` passes through no place twice, by its kind: a torus's tube short of its axis.
fn never_meets_itself(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => true,
        Surface::Torus(t) => t.minor().mm() < t.major().mm(),
        _ => false,
    }
}

/// A grown face, read on its surface.
struct Grown<'a> {
    /// Its surface, by its net where it has one that is the surface exactly.
    s: Surface,
    /// The box of its parameters.
    to: Extent2d,
    faces: Faces<'a>,
}

/// The trims of a grown face and of the face it was.
struct Faces<'a> {
    /// The old face's box on its surface, where that is a whole box of the surface as it was.
    old_box: Option<Extent2d>,
    /// The old face, where its parameters are the grown one's.
    old: Option<CellSides<'a>>,
    now: CellSides<'a>,
}

impl<'a> Grown<'a> {
    /// The grown face `now`, `was` before; `None` where its parameters have no finite box.
    fn of(was: scx_brep::Face<'a>, now: scx_brep::Face<'a>) -> Option<Self> {
        let boxed = whole_box(now);
        let to = match boxed {
            Some(b) => b,
            None => now.uv_enclosure()?,
        };
        let s = match now.surface() {
            Surface::Procedural(p)
                // a blend's own net is the blend; a revolution's or an extrusion's would be cut to
                // the box with rounding, so theirs is read by its definition
                if matches!(p.definition(), Definition::Blend(_)) =>
            {
                Surface::Nurbs(Arc::new(net_view(now.surface(), to)?.into_owned()))
            }
            s => s.clone(),
        };
        // An analytic or swept face grown by its B-spline form keeps the ends of its box, not the
        // parameters between.
        let same = matches!(
            (was.surface(), now.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
                | (Surface::Procedural(_), Surface::Procedural(_))
        );
        let old_box = whole_box(was).filter(|_| boxed.is_some());
        Some(Self {
            s,
            to,
            faces: Faces {
                old_box,
                old: same.then(|| was.cell_sides()),
                now: now.cell_sides(),
            },
        })
    }

    fn verdict(
        self,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, LocalError> {
        let Self { s, to, mut faces } = self;
        let cells = match faces.old_box {
            Some(b) => {
                let mut cells = less(to, b);
                cells.push(b);
                cells
            }
            None => vec![to],
        };
        let itself = Itself::new(&s, to, res.zone().mm(), budget, stop)?;
        let found = itself.verdict(&itself.cut_round(&cells), &mut faces, budget, stop);
        found.map_err(|e| match e {
            ItselfError::Halted(h) => h.into(),
            ItselfError::NoBox => super::LocalDefect::NoBox.into(),
        })
    }
}

impl Parts for Faces<'_> {
    /// Whether all of `cell` is the old face.
    fn known(&mut self, cell: Extent2d) -> bool {
        if let Some(b) = self.old_box {
            return b.intersect(cell) == Some(cell);
        }
        self.old
            .as_mut()
            .is_some_and(|o| o.side_of(cell) == Some(UvSide::Inside))
    }

    /// Whether none of `cell` is in the grown face.
    fn off(&mut self, cell: Extent2d) -> bool {
        self.old_box.is_none() && self.now.side_of(cell) == Some(UvSide::Outside)
    }

    /// Whether all of `cell` is proved in the grown face.
    fn inside(&mut self, cell: Extent2d) -> bool {
        self.now.side_of(cell) == Some(UvSide::Inside)
    }

    /// Whether all of `cell` is proved off the old face.
    fn fresh(&mut self, cell: Extent2d) -> bool {
        match (self.old_box, self.old.as_mut()) {
            (Some(b), _) => b.intersect(cell).is_none(),
            (None, Some(o)) => o.side_of(cell) == Some(UvSide::Outside),
            (None, None) => false,
        }
    }
}

/// The box of `f`'s parameters where its trim is all of that box, to the bit: one loop of straight
/// pcurves each on one number of `u` or of `v`, the least or the greatest of its kind; a side that
/// is one place of the surface has a point use at its number. `None` for any other trim.
fn whole_box(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    if f.loops().count() != 1 {
        return None;
    }
    let (mut us, mut vs, mut poles) = (Vec::new(), Vec::new(), Vec::new());
    for u in f.uses() {
        match u.geom() {
            UseGeom::Point(p) => poles.push(*p),
            UseGeom::Pcurve { curve, .. } => match curve {
                Curve2::Line(l) if l.direction().x == 0.0 => us.push(l.origin().x),
                Curve2::Line(l) if l.direction().y == 0.0 => vs.push(l.origin().y),
                Curve2::AngleLine(a) if a.rate() == 0.0 => match a.axis() {
                    AngleAxis::U => vs.push(a.other()),
                    AngleAxis::V => us.push(a.other()),
                },
                _ => return None,
            },
        }
    }
    let ends = |xs: &[f64], poles: Vec<f64>| {
        let span = |xs: &[f64]| {
            let lo = xs.iter().copied().reduce(f64::min)?;
            let hi = xs.iter().copied().reduce(f64::max)?;
            (lo < hi).then_some([lo, hi])
        };
        let [lo, hi] = span(xs).or_else(|| span(&[xs, &poles].concat()))?;
        xs.iter().all(|&x| x == lo || x == hi).then_some([lo, hi])
    };
    let [u0, u1] = ends(&us, poles.iter().map(|p| p.x).collect())?;
    let [v0, v1] = ends(&vs, poles.iter().map(|p| p.y).collect())?;
    Extent2d::from_bounds(u0, v0, u1, v1)
}
