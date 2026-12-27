// Written for solidcorex. Apache-2.0.
//! Drawing the body with wgpu inside egui's frame: a paint callback whose pipelines draw the
//! shaded triangles and the edges' lines into egui's render pass, against its depth buffer
//! (the app asks eframe for one, [`DEPTH_BITS`]).

use std::sync::Arc;

use eframe::egui_wgpu::{self, CallbackResources, CallbackTrait, RenderState, ScreenDescriptor};
use wgpu::util::DeviceExt as _;

use crate::scene::sub;

/// The depth buffer's bits the app asks eframe for.
pub const DEPTH_BITS: u8 = 24;

/// Bytes per vertex: position, normal, colour, three `f32` each.
const STRIDE: u64 = 9 * 4;

/// Bytes of the shader's `View`.
const UNIFORM: u64 = 28 * 4;

/// The shader: a head light, lit from both sides (a face's normal may point either way), and
/// unlit lines pulled slightly toward the eye so an edge shows over its faces.
const SHADER: &str = r"
struct View {
    view_proj: mat4x4<f32>,
    eye: vec4<f32>,
    // x: 1 when the target encodes sRGB itself, else 0
    // y: how faces are drawn: 0 head-lit, 1 zebra stripes, 2 the colour nearly as given (PF5922)
    flags: vec4<f32>,
    // the section's plane: what has dot(cut.xyz, p) >= cut.w is cut away, as
    // section::Cut::removes has it (PF10127)
    cut: vec4<f32>,
};
@group(0) @binding(0) var<uniform> view: View;

struct In {
    @location(0) pos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) colour: vec3<f32>,
};
struct Out {
    @builtin(position) clip: vec4<f32>,
    @location(0) world: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) colour: vec3<f32>,
};

@vertex
fn vs_face(v: In) -> Out {
    var o: Out;
    o.clip = view.view_proj * vec4<f32>(v.pos, 1.0);
    o.world = v.pos;
    o.normal = v.normal;
    o.colour = v.colour;
    return o;
}

@vertex
fn vs_line(v: In) -> Out {
    var o: Out;
    let c = view.view_proj * vec4<f32>(v.pos, 1.0);
    o.clip = vec4<f32>(c.x, c.y, c.z - 0.002 * c.w, c.w);
    o.world = v.pos;
    o.normal = vec3<f32>(0.0, 0.0, 0.0);
    o.colour = v.colour;
    return o;
}

fn encode(c: vec3<f32>) -> vec4<f32> {
    if view.flags.x > 0.5 {
        return vec4<f32>(c, 1.0);
    }
    return vec4<f32>(pow(c, vec3<f32>(1.0 / 2.2)), 1.0);
}

fn shaded(i: Out) -> vec4<f32> {
    let n = normalize(i.normal);
    let l = normalize(view.eye.xyz - i.world);
    if view.flags.y > 1.5 {
        return encode(i.colour * (0.8 + 0.2 * abs(dot(n, l))));
    }
    if view.flags.y > 0.5 {
        // a striped environment seen in the face: the eye's ray turned about the normal
        // (either side, as the face is lit from both), stripes by the reflected direction's
        // height
        let r = reflect(-l, select(-n, n, dot(n, l) > 0.0));
        let band = fract(r.z * 6.0);
        let on = select(0.04, 0.9, band < 0.5);
        return encode(vec3<f32>(on, on, on));
    }
    let lit = 0.3 + 0.7 * abs(dot(n, l));
    return encode(i.colour * lit);
}

@fragment
fn fs_face(i: Out) -> @location(0) vec4<f32> {
    return shaded(i);
}

@fragment
fn fs_line(i: Out) -> @location(0) vec4<f32> {
    return encode(i.colour);
}

// faces and lines of a body cut open: only these can discard, so a whole one costs nothing more
@fragment
fn fs_face_cut(i: Out) -> @location(0) vec4<f32> {
    let c = shaded(i);
    if dot(view.cut.xyz, i.world) >= view.cut.w {
        discard;
    }
    return c;
}

@fragment
fn fs_line_cut(i: Out) -> @location(0) vec4<f32> {
    if dot(view.cut.xyz, i.world) >= view.cut.w {
        discard;
    }
    return encode(i.colour);
}

// the section's fill: unlit, hatched at 45 degrees on the screen; a hair toward the eye, so it
// covers what lies in the plane, and less than a line, so its outline shows on it
@vertex
fn vs_fill(v: In) -> Out {
    var o: Out;
    let c = view.view_proj * vec4<f32>(v.pos, 1.0);
    o.clip = vec4<f32>(c.x, c.y, c.z - 0.0002 * c.w, c.w);
    o.world = v.pos;
    o.normal = v.normal;
    o.colour = v.colour;
    return o;
}

@fragment
fn fs_fill(i: Out) -> @location(0) vec4<f32> {
    let stripe = fract((i.clip.x + i.clip.y) / 9.0);
    return encode(i.colour * select(1.0, 0.45, stripe < 0.2));
}
";

/// What one frame draws: the camera and, when it changed, new geometry.
#[derive(Clone)]
pub struct Frame {
    /// Which view this is ([`VIEWS`] of them, each with its own buffers): scx's body, or the
    /// pin's beside it.
    pub slot: usize,
    /// How the faces are drawn ([`crate::display::DisplayMode::shade`]).
    pub shade: f32,
    /// The view-projection matrix, column by column, from the geometry's origin.
    pub view_proj: [f32; 16],
    /// The eye's position, from there.
    pub eye: [f32; 3],
    /// The geometry and its generation (a new generation is uploaded once).
    pub geometry: Arc<Geometry>,
    /// The plane the body is cut by and the section's fill and outline; `None` for a whole body.
    pub section: Option<Arc<Drawn>>,
}

/// A section ready to draw.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Drawn {
    /// The plane: the direction cut away and how far along it from the origin that begins.
    pub plane: [f32; 4],
    /// The fill (as faces) and the outline (as lines).
    pub geometry: Geometry,
    /// The sides of the fill's triangles, two vertices each, drawn as the fill: where one's
    /// corner lies along another's side, single precision can leave a dot open between them.
    pub seams: Geometry,
}

/// Vertex data ready to upload: triangles and lines, [`STRIDE`] bytes per vertex.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Geometry {
    /// Which geometry this is; a change uploads it.
    pub generation: u64,
    /// The place the vertices are measured from: the middle of the body, so single precision
    /// serves its size and not its place.
    pub origin: [f64; 3],
    /// The triangles' vertices, three per triangle.
    pub faces: Vec<u8>,
    /// The lines' vertices, two per segment.
    pub lines: Vec<u8>,
}

impl Geometry {
    /// No vertices yet, to be measured from `origin`.
    #[must_use]
    pub fn at(origin: [f64; 3]) -> Self {
        Self {
            origin,
            ..Self::default()
        }
    }

    /// Appends a triangle's corner.
    pub fn face(&mut self, pos: [f64; 3], normal: [f64; 3], colour: [f32; 3]) {
        push(&mut self.faces, sub(pos, self.origin), normal, colour);
    }

    /// Appends a line's end.
    pub fn line(&mut self, pos: [f64; 3], colour: [f32; 3]) {
        push(&mut self.lines, sub(pos, self.origin), [0.0; 3], colour);
    }
}

fn push(to: &mut Vec<u8>, pos: [f64; 3], normal: [f64; 3], colour: [f32; 3]) {
    let place = pos.into_iter().chain(normal).map(|x| x as f32);
    for x in place.chain(colour) {
        to.extend_from_slice(&x.to_ne_bytes());
    }
}

/// How many views can be drawn in one frame (scx's body and the pin's).
pub const VIEWS: usize = 2;

/// A geometry's vertex buffers.
#[derive(Default)]
struct Buffers {
    generation: Option<u64>,
    faces: Option<(wgpu::Buffer, u32)>,
    lines: Option<(wgpu::Buffer, u32)>,
}

impl Buffers {
    /// Uploads `g`, unless it is the one uploaded; whether it did.
    fn hold(&mut self, device: &wgpu::Device, g: &Geometry) -> bool {
        let new = self.generation != Some(g.generation);
        if new {
            self.faces = buffer(device, &g.faces);
            self.lines = buffer(device, &g.lines);
            self.generation = Some(g.generation);
        }
        new
    }
}

/// One view's uniform and vertex buffers.
struct Slot {
    uniform: wgpu::Buffer,
    bind: wgpu::BindGroup,
    body: Buffers,
    section: Buffers,
    seams: Option<(wgpu::Buffer, u32)>,
}

/// The pipelines and buffers, kept in egui's callback resources.
struct Gpu {
    faces: wgpu::RenderPipeline,
    lines: wgpu::RenderPipeline,
    /// The same, cut by the section's plane, and the section's fill.
    cut_faces: wgpu::RenderPipeline,
    cut_lines: wgpu::RenderPipeline,
    fill: wgpu::RenderPipeline,
    seams: wgpu::RenderPipeline,
    srgb: bool,
    slots: Vec<Slot>,
}

/// Makes the pipelines once, when the app starts.
pub fn install(rs: &RenderState) {
    let device = &rs.device;
    let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("lab_view"),
        source: wgpu::ShaderSource::Wgsl(SHADER.into()),
    });
    let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
        label: Some("lab_view_layout"),
        entries: &[wgpu::BindGroupLayoutEntry {
            binding: 0,
            visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Buffer {
                ty: wgpu::BufferBindingType::Uniform,
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        }],
    });
    let slots = (0..VIEWS)
        .map(|_| {
            let uniform = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("lab_view_uniform"),
                size: UNIFORM,
                usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            let bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("lab_view_bind"),
                layout: &layout,
                entries: &[wgpu::BindGroupEntry {
                    binding: 0,
                    resource: uniform.as_entire_binding(),
                }],
            });
            Slot {
                uniform,
                bind,
                body: Buffers::default(),
                section: Buffers::default(),
                seams: None,
            }
        })
        .collect();
    let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("lab_view_pipeline_layout"),
        bind_group_layouts: &[Some(&layout)],
        immediate_size: 0,
    });
    let pipeline = |topology, vs: &str, fs: &str| {
        device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("lab_view_pipeline"),
            layout: Some(&pipeline_layout),
            vertex: wgpu::VertexState {
                module: &module,
                entry_point: Some(vs),
                buffers: &[Some(wgpu::VertexBufferLayout {
                    array_stride: STRIDE,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32x3],
                })],
                compilation_options: wgpu::PipelineCompilationOptions::default(),
            },
            primitive: wgpu::PrimitiveState {
                topology,
                ..wgpu::PrimitiveState::default()
            },
            depth_stencil: egui_wgpu::depth_format_from_bits(DEPTH_BITS, 0).map(|format| {
                wgpu::DepthStencilState {
                    format,
                    depth_write_enabled: Some(true),
                    depth_compare: Some(wgpu::CompareFunction::LessEqual),
                    stencil: wgpu::StencilState::default(),
                    bias: wgpu::DepthBiasState::default(),
                }
            }),
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: &module,
                entry_point: Some(fs),
                targets: &[Some(wgpu::ColorTargetState {
                    format: rs.target_format,
                    blend: None,
                    write_mask: wgpu::ColorWrites::ALL,
                })],
                compilation_options: wgpu::PipelineCompilationOptions::default(),
            }),
            multiview_mask: None,
            cache: None,
        })
    };
    let (triangles, segments) = (
        wgpu::PrimitiveTopology::TriangleList,
        wgpu::PrimitiveTopology::LineList,
    );
    let gpu = Gpu {
        faces: pipeline(triangles, "vs_face", "fs_face"),
        lines: pipeline(segments, "vs_line", "fs_line"),
        cut_faces: pipeline(triangles, "vs_face", "fs_face_cut"),
        cut_lines: pipeline(segments, "vs_line", "fs_line_cut"),
        fill: pipeline(triangles, "vs_fill", "fs_fill"),
        seams: pipeline(segments, "vs_fill", "fs_fill"),
        srgb: rs.target_format.is_srgb(),
        slots,
    };
    rs.renderer.write().callback_resources.insert(gpu);
}

fn buffer(device: &wgpu::Device, bytes: &[u8]) -> Option<(wgpu::Buffer, u32)> {
    let count = u32::try_from(bytes.len() as u64 / STRIDE).ok()?;
    (count > 0).then(|| {
        let b = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("lab_view_vertices"),
            contents: bytes,
            usage: wgpu::BufferUsages::VERTEX,
        });
        (b, count)
    })
}

impl CallbackTrait for Frame {
    fn prepare(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        _screen: &ScreenDescriptor,
        _encoder: &mut wgpu::CommandEncoder,
        resources: &mut CallbackResources,
    ) -> Vec<wgpu::CommandBuffer> {
        let Some(gpu) = resources.get_mut::<Gpu>() else {
            return Vec::new();
        };
        let srgb = if gpu.srgb { 1.0_f32 } else { 0.0 };
        let Some(slot) = gpu.slots.get_mut(self.slot) else {
            return Vec::new();
        };
        slot.body.hold(device, &self.geometry);
        if let Some(s) = &self.section
            && slot.section.hold(device, &s.geometry)
        {
            slot.seams = buffer(device, &s.seams.lines);
        }
        let mut u = Vec::with_capacity(UNIFORM as usize);
        for x in self
            .view_proj
            .iter()
            .copied()
            .chain(self.eye)
            .chain([0.0, srgb, self.shade, 0.0, 0.0])
            .chain(self.section.as_ref().map_or([0.0; 4], |s| s.plane))
        {
            u.extend_from_slice(&x.to_ne_bytes());
        }
        queue.write_buffer(&slot.uniform, 0, &u);
        Vec::new()
    }

    fn paint(
        &self,
        _info: egui::PaintCallbackInfo,
        pass: &mut wgpu::RenderPass<'static>,
        resources: &CallbackResources,
    ) {
        let Some(gpu) = resources.get::<Gpu>() else {
            return;
        };
        let Some(slot) = gpu.slots.get(self.slot) else {
            return;
        };
        pass.set_bind_group(0, &slot.bind, &[]);
        let mut draw = |pipeline, buffer: &Option<(wgpu::Buffer, u32)>| {
            if let Some((b, n)) = buffer {
                pass.set_pipeline(pipeline);
                pass.set_vertex_buffer(0, b.slice(..));
                pass.draw(0..*n, 0..1);
            }
        };
        if self.section.is_some() {
            draw(&gpu.cut_faces, &slot.body.faces);
            draw(&gpu.fill, &slot.section.faces);
            draw(&gpu.seams, &slot.seams);
            draw(&gpu.cut_lines, &slot.body.lines);
            draw(&gpu.lines, &slot.section.lines);
        } else {
            draw(&gpu.faces, &slot.body.faces);
            draw(&gpu.lines, &slot.body.lines);
        }
    }
}
