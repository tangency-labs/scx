// Written for solidcorex. Apache-2.0.
//! Conservative projection tiles for the optional signed distance experiment.
use scx_brep::{Brep, Face, UvSide};
use scx_num::{extent2d::Extent2d, extent3d::Extent3d, interval::Ivl};
use scx_surface::Surface;
use std::io::{self, Write};

const SCALE: f64 = 1024.0;
const WIDTH: i32 = 16;

fn axis(v: [f64; 3]) -> Option<(usize, f64)> {
    let [x, y, z] = v;
    match v.map(f64::abs) {
        [1., 0., 0.] => Some((0, x)),
        [0., 1., 0.] => Some((1, y)),
        [0., 0., 1.] => Some((2, z)),
        _ => None,
    }
}

struct Span {
    axis: usize,
    sign: f64,
    origin: f64,
    start: i32,
    step: i32,
}

impl Span {
    fn new(v: [f64; 3], origin: [f64; 3], bounds: Extent3d) -> Option<Self> {
        let (axis, sign) = axis(v)?;
        let lo = *bounds.min().to_array().get(axis)? * SCALE;
        let hi = *bounds.max().to_array().get(axis)? * SCALE;
        if lo < -268_435_456. || hi > 268_435_456. {
            return None;
        }
        let start = lo.floor() as i32;
        let width = hi.ceil() as i32 - start;
        Some(Self {
            axis,
            sign,
            origin: *origin.get(axis)?,
            start,
            step: ((width + WIDTH - 1) / WIDTH).max(1),
        })
    }

    // On a signed coordinate axis, converting a closed world interval back
    // to the parameter needs just one enclosed subtraction and an exact sign.
    fn parameter(&self, index: i32) -> Ivl {
        let start = self.start + index * self.step;
        let interval = Ivl::new(
            f64::from(start) / SCALE,
            f64::from(start + self.step) / SCALE,
        );
        let d = interval.sub_ulp(Ivl::from(self.origin));
        if self.sign > 0. {
            d
        } else {
            Ivl::new(-d.hi, -d.lo)
        }
    }
}

#[derive(Default)]
struct Tiles {
    header: [i32; 6],
    mask: [u32; 8],
    offset: f64,
}

fn tiles(body: &Brep, face: Face<'_>) -> Option<Tiles> {
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    // Include each rim among the competing boxes, even for tolerant joins.
    if !face
        .uses()
        .all(|u| u.edge().fins().any(|fin| fin.face != face.id()))
    {
        return None;
    }
    let support = scx_bodyq::outward_plane(body, face.id()).ok()?;
    let (n, sign) = axis(support.outward.to_point().to_array())?;
    let origin = support.point.to_array();
    let bounds = face.bounding_box()?;
    let u = Span::new(plane.frame().x().to_point().to_array(), origin, bounds)?;
    let v = Span::new(plane.frame().y().to_point().to_array(), origin, bounds)?;
    if u.axis == v.axis || n == u.axis || n == v.axis {
        return None;
    }
    let outward = (n as i32 + 1) * if sign > 0. { 1 } else { -1 };
    let mut result = Tiles {
        header: [outward, u.axis as i32, u.start, v.start, u.step, v.step],
        offset: *origin.get(n)?,
        ..Tiles::default()
    };
    let mut sides = face.cell_sides();
    for j in 0..WIDTH {
        let y = v.parameter(j);
        for i in 0..WIDTH {
            let x = u.parameter(i);
            let cell = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?;
            if sides.side_of(cell) == Some(UvSide::Inside) {
                let bit = (j * WIDTH + i) as usize;
                *result.mask.get_mut(bit / 32)? |= 1 << (bit % 32);
            }
        }
    }
    Some(result)
}

pub(super) fn write(body: &Brep, out: &mut impl Write) -> io::Result<()> {
    for face in body.faces() {
        let entry = tiles(body, face).unwrap_or_default();
        for word in entry.header {
            out.write_all(&word.to_le_bytes())?;
        }
        for word in entry.mask {
            out.write_all(&word.to_le_bytes())?;
        }
        out.write_all(&entry.offset.to_le_bytes())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    fn drum(frame: &Frame) -> io::Result<Brep> {
        Ok(scx_make::cylinder(
            frame,
            Length::from_mm(3.),
            Length::from_mm(7.),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .map_err(crate::problem)?
        .body)
    }

    #[test]
    fn disk_tiles_include_centre_but_exclude_box_corners() -> io::Result<()> {
        let body = drum(&Frame::WORLD)?;
        let mut dirs = Vec::new();
        for patch in body.faces().filter_map(|face| tiles(&body, face)) {
            let [normal, ..] = patch.header;
            dirs.push(normal);
            assert_eq!(patch.offset, if normal > 0 { 7. } else { 0. });
            let [first, _, _, _, middle, _, _, last] = patch.mask;
            assert_ne!(middle & (1 << 8), 0);
            assert_eq!(first & 1, 0);
            assert_eq!(last >> 31, 0);
        }
        dirs.sort();
        assert_eq!(dirs, [-3, 3]);
        Ok(())
    }

    #[test]
    fn never_snap_a_tilted_frame() -> io::Result<()> {
        let frame = Frame::new(Point3::new(1., 2., 3.), Vec3::new(1e-7, 0., 1.), Vec3::Y)
            .ok_or_else(|| io::Error::other("invalid frame"))?;
        let body = drum(&frame)?;
        assert!(body.faces().all(|face| tiles(&body, face).is_none()));
        Ok(())
    }
}
