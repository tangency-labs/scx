// Written for solidcorex. Apache-2.0.
//! The camera of a saved view: a `CAMERA_MODEL_D3` with its `VIEW_VOLUME`.

use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Param};

use super::Skip;
use crate::callouts::{boxed, frame, measure};

/// From where a view is seen, and how much of the model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    /// The view reference system. What its axes mean depends on [`Camera::setup`]; ask
    /// [`Camera::looks`], [`Camera::up`] and [`Camera::right`].
    pub at: Frame,
    /// How the camera is set up.
    pub setup: Setup,
    /// Parallel or central.
    pub projection: Projection,
    /// The projection point, as the file has it: at the origin of the view reference system
    /// where the setup is the practice's.
    pub point: Point3,
    /// The distance from the projection point to the view plane, mm, as the file has it.
    pub distance: f64,
    /// The part of the view plane that is shown.
    pub window: Window,
    /// The distance of the plane in front of which nothing is shown, where it clips.
    pub front: Option<f64>,
    /// The distance of the plane behind which nothing is shown, where it clips.
    pub back: Option<f64>,
    /// Whether what lies beside the window is cut off.
    pub sides: bool,
}

/// How a file sets its cameras up.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Setup {
    /// As the practice says (§9.4.2.6): the eye is the origin of the view reference system and
    /// looks along its z axis, and the view plane is where the target is.
    Practice,
    /// As ISO 10303-46 has it and AP203 files write it: the view plane goes through the origin
    /// and the z axis points from the target to the eye. Any camera with no positive distance
    /// to its view plane is taken so.
    Part46,
}

/// The kind of projection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Projection {
    /// Parallel (`.PARALLEL.`).
    Parallel,
    /// Central, in perspective (`.CENTRAL.`).
    Central,
}

/// The rectangle of the view plane that is shown, in the x and y of the view reference system.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Window {
    /// Its corner with the least x and y, mm. The practice puts it so that the window's centre is
    /// on the z axis.
    pub corner: [f64; 2],
    /// Its size, mm.
    pub size: [f64; 2],
}

impl Camera {
    /// The direction from the eye into the model.
    #[must_use]
    pub fn looks(&self) -> Vec3 {
        let z = self.at.z().as_vec();
        match self.setup {
            Setup::Practice => z,
            Setup::Part46 => -z,
        }
    }

    /// The direction that is up on the screen.
    #[must_use]
    pub fn up(&self) -> Vec3 {
        self.at.y().as_vec()
    }

    /// The direction that is to the right on the screen. For a camera set up as the practice says
    /// it is against the view reference system's x axis: that system is right-handed and its z
    /// axis points away from the viewer.
    #[must_use]
    pub fn right(&self) -> Vec3 {
        self.looks().cross(self.up())
    }

    /// The point the view is centred on: the window's centre, in the model.
    #[must_use]
    pub fn target(&self) -> Point3 {
        let [x, y] = [0, 1].map(|k| {
            let (c, s) = if k == 0 {
                (self.window.corner[0], self.window.size[0])
            } else {
                (self.window.corner[1], self.window.size[1])
            };
            c + 0.5 * s
        });
        self.at.to_world(Point3::new(x, y, self.distance))
    }

    /// The scale of the view as §10.2.2.4 defines it: the radius of the circle round the window
    /// over the distance of the view plane, so 0.25 is 100 %. None without a positive distance.
    #[must_use]
    pub fn scale(&self) -> Option<f64> {
        let [x, y] = self.window.size;
        (self.distance > 0.0).then(|| 0.5 * hypot(x, y) / self.distance)
    }
}

/// The camera of the view reference system `at` and the `VIEW_VOLUME` `volume`.
pub(super) fn camera(
    ex: &Exchange,
    p42: &Reader<'_>,
    at: u64,
    volume: u64,
) -> Result<Camera, Skip> {
    let len = p42.units().len;
    let p = ex
        .get(volume)
        .filter(|v| v.name() == "VIEW_VOLUME")
        .ok_or(Skip::Camera)?
        .params();
    let reference = |k: usize| p.get(k).and_then(Param::as_ref_id).ok_or(Skip::Camera);
    let mm = |k: usize| {
        p.get(k)
            .and_then(measure)
            .map(|v| v * len)
            .filter(|v| v.is_finite())
            .ok_or(Skip::Camera)
    };
    let clips = |k: usize| p.get(k).and_then(Param::as_bool).ok_or(Skip::Camera);
    let window = boxed(ex, p42, reference(8)?).map_err(|_| Skip::Camera)?;
    let distance = mm(2)?;
    let [x, y, _] = window.at.origin().to_array();
    Ok(Camera {
        at: frame(p42, at).map_err(|_| Skip::Camera)?,
        setup: if distance > 0.0 {
            Setup::Practice
        } else {
            Setup::Part46
        },
        projection: match p.first().and_then(Param::as_enum) {
            Some("PARALLEL") => Projection::Parallel,
            Some("CENTRAL") => Projection::Central,
            _ => return Err(Skip::Camera),
        },
        point: Point3::from_array(p42.point(reference(1)?).map_err(|_| Skip::Camera)?),
        distance,
        window: Window {
            corner: [x, y],
            size: window.size,
        },
        front: if clips(4)? { Some(mm(3)?) } else { None },
        back: if clips(6)? { Some(mm(5)?) } else { None },
        sides: clips(7)?,
    })
}
