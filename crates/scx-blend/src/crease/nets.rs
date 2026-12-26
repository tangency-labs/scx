// Written for solidcorex. Apache-2.0.

//! What the ring route reads a body's net faces as (rows `PF6508`, `PF6451`).
//!
//! A ball or a plane written as a rational net is that ball or plane, and the rounds of its rims
//! are decided and measured from the same numbers. A [`Nets`] holds those readings, each proved
//! over the whole face within the approximation tolerance by [`scx_surface::recognize`]'s
//! certificate. Nothing is taken from samples. A face not proved has no entry, and is what it is
//! written as.
//!
//! The readings choose the route and with it the body, so they are geometry promotion (row
//! `PF6194`): where the operation promotes none ([`Cx::promotes`](scx_brep::op::Cx::promotes))
//! nothing is read, every net is what it is written as, and the plan goes on as for any net.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use crate::flat::{Halt, proved_plane_or_ball};

/// The readings of a body's net faces (module docs). The default one reads every face as it is
/// written, whatever it is asked.
#[derive(Default)]
pub(crate) struct Nets {
    promotes: bool,
    read: BTreeMap<FaceId, Surface>,
}

impl Nets {
    /// No face read yet; `promotes` is the operation's `Cx::promotes`.
    pub(crate) const fn new(promotes: bool) -> Self {
        Self {
            promotes,
            read: BTreeMap::new(),
        }
    }

    /// Whether a net may be read as what it is proved to be.
    pub(crate) const fn promotes(&self) -> bool {
        self.promotes
    }

    /// Reads `face` as the plane or the sphere it is proved to be within `tol`, where it is a net
    /// and the operation promotes geometry.
    ///
    /// # Errors
    ///
    /// [`Halt`] where the budget runs out or the call is stopped.
    ///
    /// perf: at most one recognition a net face, on a plan of ball rims only.
    pub(crate) fn read(
        &mut self,
        body: &Brep,
        face: FaceId,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let net = matches!(body.face(face).map(Face::surface), Some(Surface::Nurbs(_)));
        if self.promotes
            && net
            && !self.read.contains_key(&face)
            && let Some(s) = proved_plane_or_ball(body, face, tol, budget, stop)?
        {
            self.read.insert(face, s);
        }
        Ok(())
    }

    /// Reads `face` as `on`, the plane, cylinder or cone its net is proved to be
    /// ([`crate::flat::read_as`]).
    pub(crate) fn give(&mut self, face: FaceId, on: Surface) {
        self.read.insert(face, on);
    }

    /// Reads the net faces beside `edges`.
    ///
    /// # Errors
    ///
    /// [`Nets::read`]'s.
    pub(crate) fn read_beside(
        &mut self,
        body: &Brep,
        edges: impl IntoIterator<Item = EdgeId>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        for e in edges.into_iter().filter_map(|e| body.edge(e)) {
            for f in e.fins() {
                self.read(body, f.face, tol, budget, stop)?;
            }
        }
        Ok(())
    }

    /// The surface `face` is read as: its reading, or its own.
    pub(crate) fn surface<'s>(&'s self, body: &'s Brep, face: FaceId) -> Option<&'s Surface> {
        self.of(face).or_else(|| body.face(face).map(Face::surface))
    }

    /// The surface a net `face` is read as.
    pub(crate) fn of(&self, face: FaceId) -> Option<&Surface> {
        self.read.get(&face)
    }
}
