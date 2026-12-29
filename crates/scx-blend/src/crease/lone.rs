// Written for solidcorex. Apache-2.0.
//! One round or chamfer read by itself, for a route that knows what the blend takes before it is
//! planned ([`crate::used_up`]): its section as [`section`] reads it, places measured along and
//! across it, and its region run on past both ends.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Blend;

use super::{CreaseError, Cut, Nets, Round, Turned, region, section, turned_region, unit};
use crate::flat::Flats;
use crate::{BlendAsk, InsertError};

/// The blend of one edge ([`Round`]), of constant size on a line or an arc.
pub(crate) struct Lone(Round);

/// Where a point stands against the blend: how far along the edge from its start (mm, or radians
/// about the axis), and how far in from the edge on the face asked about.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Place {
    /// Along the edge.
    pub(crate) along: f64,
    /// In from the edge toward the foot, in mm, enclosed. A point `d` away stands within `d` of it.
    pub(crate) in_mm: Ivl,
}

/// A blend's section under its flat top, in the plane square to the edge: how far in from the
/// edge a point stands, and how far below the top. Enclosed from the feet as they are stored.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Under {
    /// How far in the foot on the top stands.
    pub(crate) foot: Ivl,
    /// How far below the top the foot on the wall stands.
    pub(crate) low: Ivl,
    /// The unit normal of the line through both feet, away from the edge.
    pub(crate) normal: [Ivl; 2],
    /// The most either distance [`Under::clear`] reads changes for each mm a point moves: 1 but for
    /// rounding, the way in and the way down being stored vectors.
    pub(crate) stretch: f64,
}

impl Under {
    /// The least a point `in_mm` in and `below` the top stands clear of the blend's solid;
    /// negative where it is not known to. The solid lies between the edge and the line
    /// through the feet, a round's arc bending toward the edge, and no deeper than the wall's
    /// foot. A point `d` away is clear by [`Under::stretch`] times `d` less at most.
    pub(crate) fn clear(&self, in_mm: Ivl, below: Ivl) -> f64 {
        let [x, y] = self.normal;
        let line = (in_mm - self.foot) * x + below * y;
        line.lo.max((below - self.low).lo)
    }
}

/// `v` as the numbers it is.
fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

impl Lone {
    /// The blend of `edge` as ask `ask_index` gives it; `None` where the section is not one this
    /// module reads, tapers, stands on a wall that bends across the edge, or goes a whole turn.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, or a reading of the edge that fails.
    pub(crate) fn read(
        body: &Brep,
        (ask_index, ask): (usize, &BlendAsk),
        edge: EdgeId,
        nets: &Nets,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let mut flats = Flats::default();
        let read = section(
            body, 0, ask_index, ask, edge, true, nets, &mut flats, budget, cx,
        )?;
        Ok(read
            .ok()
            .filter(|r| {
                r.taper.is_none()
                    && r.walls.iter().all(Option::is_none)
                    && r.blend.is_some()
                    && r.turned.as_ref().is_none_or(|t| !t.whole)
            })
            .map(Self))
    }

    /// The blend's definition.
    pub(crate) const fn blend(&self) -> Option<&Blend> {
        self.0.blend.as_ref()
    }

    /// How far the foot on `face` stands from the edge.
    pub(crate) fn foot(&self, face: FaceId) -> Option<Ivl> {
        Some(exact(self.toward(face)?).norm())
    }

    /// The blend's section between the plane face `top`, whose unit direction into the part is
    /// `down`, and its other face.
    pub(crate) fn section_under(&self, top: FaceId, down: Vec3) -> Option<Under> {
        let k = self.0.faces.iter().position(|f| *f == top)?;
        let on_top = *self.0.feet.get(k)?;
        let on_wall = *self.0.feet.get(1 - k)?;
        let (into, on_wall) = (exact(on_top).unit()?, exact(on_wall));
        let (foot, low) = (exact(on_top).norm(), on_wall.dot(exact(down)));
        let (x, y) = (low, foot - on_wall.dot(into));
        let long = (x.square() + y.square()).sqrt();
        // the way in is square to the way down, about an arc at each of its places, but for rounding
        let slant = match &self.0.turned {
            None => into.dot(exact(down)).mag(),
            Some(t) => {
                let axis = exact(t.axis);
                let w = exact(down) - axis * axis.dot(exact(down));
                norm3_upper([w.x.mag(), w.y.mag(), w.z.mag()])
            }
        };
        let most = exact(down).dot(exact(down)).hi.max(1.0);
        let stretch = (Ivl::from(most) + Ivl::from(slant)).sqrt().hi;
        (low.is_positive() && long.is_positive()).then_some(Under {
            foot,
            low,
            normal: [x / long, y / long],
            stretch,
        })
    }

    fn toward(&self, face: FaceId) -> Option<Vec3> {
        let k = self.0.faces.iter().position(|f| *f == face)?;
        self.0.feet.get(k).copied()
    }

    /// How far the edge runs, as [`Place::along`] measures it.
    pub(crate) fn run(&self, body: &Brep) -> Option<f64> {
        if let Some(t) = &self.0.turned {
            return Some(t.sweep);
        }
        let e = body.edge(self.0.edge)?;
        Some((e.end().point() - e.start().point()).length())
    }

    /// Where `p`, a point of the plane face `face` or one under it, stands. `None` with no direction
    /// in from the edge.
    pub(crate) fn place(&self, face: FaceId, p: Point3) -> Option<Place> {
        let r = &self.0;
        let into = exact(self.toward(face)?).unit()?;
        let from = |o: Point3| p.map(Ivl::from) - o.map(Ivl::from);
        let Some(t) = &r.turned else {
            return Some(Place {
                along: (p - r.start).dot(r.dir),
                in_mm: from(r.start).dot(into),
            });
        };
        let axis = exact(t.axis);
        let away = from(t.centre);
        let away = (away - axis * away.dot(axis)).norm();
        let in_mm = (away - Ivl::from(t.radius)) * exact(r.start - t.centre).unit()?.dot(into);
        let out = unit(r.start - t.centre)?;
        let w = p - t.centre;
        let w = w - t.axis * w.dot(t.axis);
        // from the arc's middle, so that an arc past a half turn reads each of its sides near it
        let mid = t.turn(out, 0.5 * t.sweep);
        let angle = fmath::atan2(t.axis.cross(mid).dot(w), mid.dot(w));
        Some(Place {
            along: 0.5 * t.sweep + angle,
            in_mm,
        })
    }

    /// The unit direction in from the edge along the plane face `face`, at the place along the edge where
    /// `p` stands.
    pub(crate) fn inward(&self, face: FaceId, p: Point3) -> Option<Vec3> {
        let into = unit(self.toward(face)?)?;
        let Some(t) = &self.0.turned else {
            return Some(into);
        };
        Some(t.turn(into, self.place(face, p)?.along))
    }

    /// Whether the edge is an arc.
    pub(crate) const fn is_turned(&self) -> bool {
        self.0.turned.is_some()
    }

    /// The point inside the segment from `a` to `b` nearest an arc's axis: over a line the
    /// distance in from an arc turns there. `None` at an end, and for a straight edge.
    pub(crate) fn nearest_axis(&self, a: Point3, b: Point3) -> Option<Point3> {
        let t = self.0.turned.as_ref()?;
        let flat = |w: Vec3| w - t.axis * w.dot(t.axis);
        let run = flat(b - a);
        let at = flat(t.centre - a).dot(run) / run.dot(run);
        (at > 0.0 && at < 1.0).then(|| a + (b - a) * at)
    }

    /// The points of a circle about `centre` of radius `b`, in the plane face `face`, where its
    /// distance from the edge or its place along it can be greatest or least.
    pub(crate) fn turning(&self, face: FaceId, centre: Point3, b: f64) -> Vec<Point3> {
        let r = &self.0;
        let Some(into) = self.toward(face).and_then(unit) else {
            return Vec::new();
        };
        let dirs = match &r.turned {
            None => vec![into, r.dir],
            Some(t) => {
                let w = centre - t.centre;
                let w = w - t.axis * w.dot(t.axis);
                let d = w.length();
                let Some(u) = unit(w) else {
                    return Vec::new();
                };
                let side = t.axis.cross(u);
                // the lines through the axis that touch the circle
                let s = b / d;
                let touching = if s < 1.0 {
                    let c = (1.0 - s * s).sqrt();
                    vec![side * c - u * s, side * -c - u * s]
                } else {
                    Vec::new()
                };
                let mut dirs = vec![u];
                dirs.extend(touching);
                dirs
            }
        };
        dirs.into_iter()
            .flat_map(|d| [centre + d * b, centre - d * b])
            .collect()
    }

    /// The solid between the blend and its edge, over `[from, to]` along the edge, and its face on
    /// the blend. `None` where the region is not one [`region`] or [`turned_region`] makes.
    ///
    /// # Errors
    ///
    /// The region's own.
    pub(crate) fn region(
        &self,
        body: &Brep,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<(Brep, FaceId)>, CreaseError> {
        let r = &self.0;
        let made = if let Some(t) = &r.turned {
            let back = |w: Vec3| t.turn(w, from);
            let run = Turned {
                sweep: to - from,
                ..*t
            };
            let r = Round {
                start: t.centre + back(r.start - t.centre),
                dir: back(r.dir),
                feet: r.feet.map(back),
                circle: r.circle.map(|(c, rad)| (back(c), rad)),
                turned: Some(run),
                ..r.clone()
            };
            turned_region(&r, &run, &[None, None], &[], None, budget, cx)?
        } else {
            let cut = |x: f64, normal: Vec3| Cut {
                at: r.start + r.dir * x,
                normal,
                past: None,
                cliff: None,
                on: None,
                gap: None,
                crossing: None,
                wall: None,
                beside: None,
                end_wall: None,
                touches: false,
                against: None,
                ledge: false,
                owed: None,
            };
            let cuts = [cut(from, r.dir), cut(to, -r.dir)];
            region(r, &cuts, &[], None, body, budget, cx)?
        };
        Ok(made.ok())
    }
}
