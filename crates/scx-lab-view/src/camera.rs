// Written for solidcorex. Apache-2.0.
//! The orbit camera: it looks at a target from a distance, turned about the z axis (`yaw`) and
//! raised toward it (`pitch`), z up as in a CAD view; its rays and projections for picking and
//! its matrix for drawing come from the same frame.

use scx_num::fmath;

use crate::scene::{cross, dot, norm, sub};

/// The vertical field of view, in radians.
const FOV: f64 = 0.6;

/// An orbit camera.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Camera {
    /// The point looked at.
    pub target: [f64; 3],
    /// The eye's distance from the target.
    pub distance: f64,
    /// The turn about z, in radians.
    pub yaw: f64,
    /// The rise toward z, in radians, within a right angle either way.
    pub pitch: f64,
    /// The centre of the sphere holding what is drawn ([`Camera::hold`]).
    pub centre: [f64; 3],
    /// That sphere's radius: the near and far planes keep all of it, wherever the target is.
    pub radius: f64,
}

/// The camera's frame for one view: the eye, its axes and the view's shape.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Eye {
    /// The eye's position.
    pub at: [f64; 3],
    /// Toward the target.
    pub forward: [f64; 3],
    /// The screen's right.
    pub right: [f64; 3],
    /// The screen's up.
    pub up: [f64; 3],
    /// Half the view's height at distance 1.
    pub half: f64,
    /// Width over height.
    pub aspect: f64,
    /// The near plane's distance.
    pub near: f64,
    /// The far plane's distance.
    pub far: f64,
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    if n > 0.0 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        a
    }
}

impl Camera {
    /// A camera looking at a body of `radius` about `centre` from an iso view.
    pub fn framing(centre: [f64; 3], radius: f64) -> Self {
        Self {
            target: centre,
            distance: radius / fmath::tan(FOV / 2.0) * 1.15,
            yaw: -0.9,
            pitch: 0.5,
            centre,
            radius,
        }
    }

    /// The camera moved back so a view `aspect` wide per unit high, narrower than high (beside
    /// solidcore's), holds across what it held upward.
    #[must_use]
    pub fn across(mut self, aspect: f64) -> Self {
        if aspect > 0.0 && aspect < 1.0 {
            self.distance /= aspect;
        }
        self
    }

    /// Keeps the spheres (centre, radius) of all that is drawn between the near and far
    /// planes: the view stays, the planes follow. A body can grow or move while the view is
    /// kept (a value dragged, the solidcore side), and the target leaves its centre by a pan.
    pub fn hold(&mut self, drawn: impl IntoIterator<Item = ([f64; 3], f64)>) {
        let mut drawn = drawn.into_iter();
        let Some((centre, mut radius)) = drawn.next() else {
            return;
        };
        for (c, r) in drawn {
            radius = radius.max(norm(sub(c, centre)) + r);
        }
        self.centre = centre;
        self.radius = radius;
    }

    /// The frame for a view `aspect` wide per unit high.
    pub fn eye(&self, aspect: f64) -> Eye {
        let (sy, cy) = fmath::sin_cos(self.yaw);
        let (sp, cp) = fmath::sin_cos(self.pitch);
        let back = [cp * cy, cp * sy, sp];
        let at = [
            self.target[0] + self.distance * back[0],
            self.target[1] + self.distance * back[1],
            self.target[2] + self.distance * back[2],
        ];
        let forward = [-back[0], -back[1], -back[2]];
        let right = unit(cross(forward, [0.0, 0.0, 1.0]));
        let up = cross(right, forward);
        // the sphere's depth, a quarter wider for the normals and marks drawn about the body
        let depth = dot(sub(self.centre, at), forward);
        let reach = 1.25 * self.radius;
        let near = (depth - reach).max(self.distance * 1e-3);
        let far = (depth + reach).max(2.0 * near);
        Eye {
            at,
            forward,
            right,
            up,
            half: fmath::tan(FOV / 2.0),
            aspect: if aspect > 0.0 { aspect } else { 1.0 },
            near,
            far,
        }
    }

    /// Turns the view by a drag of `dx`, `dy` pixels.
    pub fn orbit(&mut self, dx: f64, dy: f64) {
        self.yaw -= dx * 0.008;
        self.pitch = (self.pitch + dy * 0.008).clamp(-1.55, 1.55);
    }

    /// Moves the target by a drag of `dx`, `dy` pixels in a view `height` pixels high.
    pub fn pan(&mut self, dx: f64, dy: f64, height: f64) {
        let e = self.eye(1.0);
        let per_pixel = 2.0 * e.half * self.distance / height.max(1.0);
        for ((t, r), u) in self.target.iter_mut().zip(e.right).zip(e.up) {
            *t += (-dx * r + dy * u) * per_pixel;
        }
    }

    /// Moves the eye toward the target (`steps` > 0) or away.
    pub fn zoom(&mut self, steps: f64) {
        self.distance = (self.distance * fmath::exp(-steps * 0.0015))
            .clamp(self.radius * 1e-3, self.radius * 1e3);
    }
}

impl Eye {
    /// The ray through the view's point `(x, y)`, each in `[-1, 1]`, y up.
    pub fn ray(&self, x: f64, y: f64) -> ([f64; 3], [f64; 3]) {
        let sx = x * self.half * self.aspect;
        let sy = y * self.half;
        let d = [
            self.forward[0] + sx * self.right[0] + sy * self.up[0],
            self.forward[1] + sx * self.right[1] + sy * self.up[1],
            self.forward[2] + sx * self.right[2] + sy * self.up[2],
        ];
        (self.at, d)
    }

    /// Where `p` shows in the view, each coordinate in `[-1, 1]` when on screen, y up; `None`
    /// before the near plane.
    pub fn project(&self, p: [f64; 3]) -> Option<[f64; 2]> {
        let v = [p[0] - self.at[0], p[1] - self.at[1], p[2] - self.at[2]];
        let z = dot(v, self.forward);
        (z > self.near).then(|| {
            [
                dot(v, self.right) / (z * self.half * self.aspect),
                dot(v, self.up) / (z * self.half),
            ]
        })
    }

    /// How deep `p` lies before the eye.
    pub fn depth(&self, p: [f64; 3]) -> f64 {
        dot(sub(p, self.at), self.forward)
    }

    /// The same frame with its places measured from `origin`, as a drawing's vertices are.
    #[must_use]
    pub const fn from(self, origin: [f64; 3]) -> Self {
        Self {
            at: sub(self.at, origin),
            ..self
        }
    }

    /// The view-projection matrix (right-handed, depth 0 at the near plane to 1 at the far),
    /// column by column.
    pub fn matrix(&self) -> [f32; 16] {
        let f = 1.0 / self.half;
        let (n, fa) = (self.near, self.far);
        let (r, u, b) = (
            self.right,
            self.up,
            [-self.forward[0], -self.forward[1], -self.forward[2]],
        );
        // view rows: right, up, back; translation -row·eye
        let view = [
            [r[0], r[1], r[2], -dot(r, self.at)],
            [u[0], u[1], u[2], -dot(u, self.at)],
            [b[0], b[1], b[2], -dot(b, self.at)],
            [0.0, 0.0, 0.0, 1.0],
        ];
        let proj = [
            [f / self.aspect, 0.0, 0.0, 0.0],
            [0.0, f, 0.0, 0.0],
            [0.0, 0.0, fa / (n - fa), n * fa / (n - fa)],
            [0.0, 0.0, -1.0, 0.0],
        ];
        // column `c` of proj * view: proj times view's column `c`
        let mut out = [0.0_f32; 16];
        for (k, o) in out.iter_mut().enumerate() {
            let (col, row) = (k / 4, k % 4);
            let p = proj.get(row).copied().unwrap_or_default();
            let s: f64 = p
                .iter()
                .zip(&view)
                .map(|(a, v)| a * v.get(col).copied().unwrap_or_default())
                .sum();
            *o = s as f32;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::Camera;
    use crate::scene::{dot, sub};

    #[test]
    fn the_target_projects_to_the_middle_and_the_matrix_agrees() {
        let c = Camera::framing([1.0, 2.0, 3.0], 5.0);
        let e = c.eye(1.5);
        let p = e.project([1.0, 2.0, 3.0]).unwrap_or([9.0, 9.0]);
        assert!(p[0].abs() < 1e-12 && p[1].abs() < 1e-12, "{p:?}");
        // A point off the target: the matrix's clip x/w and y/w match project.
        let q = [3.0, -1.0, 4.0];
        let m = e.matrix();
        let col = |k: usize| f64::from(m[k]);
        let clip = |row: usize| {
            col(row) * q[0] + col(4 + row) * q[1] + col(8 + row) * q[2] + col(12 + row)
        };
        let w = clip(3);
        let s = e.project(q).unwrap_or([9.0, 9.0]);
        assert!(
            (clip(0) / w - s[0]).abs() < 1e-5,
            "{} {}",
            clip(0) / w,
            s[0]
        );
        assert!((clip(1) / w - s[1]).abs() < 1e-5);
        let z = clip(2) / w;
        assert!((0.0..=1.0).contains(&z), "{z}");
        // The ray through a projected point passes through it.
        let (o, d) = e.ray(s[0], s[1]);
        let t = (q[0] - o[0]) / d[0];
        assert!((o[1] + t * d[1] - q[1]).abs() < 1e-9);
    }

    #[test]
    fn a_narrow_view_holds_the_body_across() {
        for aspect in [0.4, 1.0, 2.0] {
            let e = Camera::framing([0.0; 3], 5.0).across(aspect).eye(aspect);
            for d in [e.right, e.up] {
                let p = e.project(d.map(|x| 5.0 * x)).unwrap_or([9.0, 9.0]);
                assert!(p[0].abs() < 1.0 && p[1].abs() < 1.0, "{aspect} {p:?}");
            }
        }
    }

    /// Both ends of the sphere (centre, radius) along the view lie between the planes.
    fn holds(c: &Camera, centre: [f64; 3], radius: f64) {
        let e = c.eye(1.5);
        let z = dot(sub(centre, e.at), e.forward);
        assert!(e.near <= z - radius && z + radius <= e.far, "{e:?} {z}");
    }

    #[test]
    fn the_planes_keep_the_body_after_a_pan_and_after_it_grew() {
        // The target 2.5 radii before or behind the body: planes about the target cut it.
        let mut c = Camera::framing([0.0; 3], 1.0);
        c.pitch = 0.0;
        c.yaw = 0.0;
        c.target = [-2.5, 0.0, 0.0];
        holds(&c, [0.0; 3], 1.0);
        c.target = [2.5, 0.0, 0.0];
        holds(&c, [0.0; 3], 1.0);
        // Grown to 2.5 radii with the view kept, and beside a second body.
        let mut c = Camera::framing([0.0; 3], 1.0);
        c.hold([([0.0; 3], 2.5)]);
        holds(&c, [0.0; 3], 2.5);
        c.hold([([0.0; 3], 1.0), ([0.5, 0.0, 0.0], 1.5)]);
        holds(&c, [0.5, 0.0, 0.0], 1.5);
    }
}
