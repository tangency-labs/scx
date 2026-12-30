// Written for solidcorex. Apache-2.0.
//! The space a closed sheet encloses ([`Brep::enclosed_region`]).

use crate::brep::Brep;
use crate::id::RegionId;
use crate::record::FaceSide;

impl Brep {
    /// The region a closed sheet in one piece encloses: every face lies between one shell of the
    /// outside and one shell of another empty region, as the faces of a solid with its material taken
    /// out do. `None` for any other body, most at their first face. `charge` is asked for each face
    /// before it is read, and for the shells before the last test.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn enclosed_region<E>(
        &self,
        mut charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<RegionId>, E> {
        let mut one = None;
        for f in self.faces() {
            charge(1)?;
            let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s));
            let (out, within) = match [front, back].map(|s| s.region().is_outside()) {
                [true, false] => (front, back),
                [false, true] => (back, front),
                _ => return Ok(None),
            };
            let sides = (out.id(), within.id(), within.region().id());
            if *one.get_or_insert(sides) != sides {
                return Ok(None);
            }
        }
        let Some((_, _, region)) = one else {
            return Ok(None);
        };
        // (the region has no other shell: a sheet within this one would be left out of the solid)
        charge(self.shells().len())?;
        let whole = self.regions().len() == 2
            && (self.region(region)).is_some_and(|r| !r.is_solid() && r.shells().count() == 1);
        Ok(whole.then_some(region))
    }
}
