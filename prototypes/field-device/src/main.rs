// Written for SCX. Trusted generated vectors only.
#![forbid(unsafe_code)]
#![expect(
    clippy::disallowed_types,
    reason = "it measures the wait for the GPU, no result depends on it"
)]
use serde_json::Value;
use std::time::Instant;
use wgpu::{BufferUsages as U, util::DeviceExt, *};

struct Host(Device, Queue);

impl Host {
    fn buffer(&self, words: &[u32], usage: U) -> Buffer {
        self.0.create_buffer_init(&util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(words),
            usage,
        })
    }

    fn pipeline(&self, shader: &ShaderModule, entry: &str) -> ComputePipeline {
        self.0.create_compute_pipeline(&ComputePipelineDescriptor {
            label: None,
            layout: None,
            module: shader,
            entry_point: Some(entry),
            compilation_options: Default::default(),
            cache: None,
        })
    }

    fn pass(
        &self,
        encoder: &mut CommandEncoder,
        pipeline: &ComputePipeline,
        bindings: &[(u32, &Buffer)],
        count: u32,
        indirect: Option<&Buffer>,
    ) {
        let group = self.0.create_bind_group(&BindGroupDescriptor {
            label: None,
            layout: &pipeline.get_bind_group_layout(0),
            entries: &bindings
                .iter()
                .map(|(i, b)| BindGroupEntry {
                    binding: *i,
                    resource: b.as_entire_binding(),
                })
                .collect::<Vec<_>>(),
        });
        let mut pass = encoder.begin_compute_pass(&Default::default());
        pass.set_pipeline(pipeline);
        pass.set_bind_group(0, &group, &[]);
        if let Some(args) = indirect {
            pass.dispatch_workgroups_indirect(args, 0);
        } else {
            pass.dispatch_workgroups(count, 1, 1);
        }
    }

    // Results become host-visible only after the submission and map complete.
    fn finish(
        &self,
        mut encoder: CommandEncoder,
        output: &Buffer,
        job: Option<&Buffer>,
        cancel_after_submit: bool,
    ) -> (Vec<u32>, f64) {
        let size = output.size() + if job.is_some() { 256 } else { 0 };
        let read = self.0.create_buffer(&BufferDescriptor {
            label: None,
            size,
            usage: U::MAP_READ | U::COPY_DST,
            mapped_at_creation: false,
        });
        encoder.copy_buffer_to_buffer(output, 0, &read, 0, output.size());
        if let Some(j) = job {
            encoder.copy_buffer_to_buffer(j, 0, &read, output.size(), 256);
        }
        self.1.submit([encoder.finish()]);
        let t = Instant::now();
        let (tx, rx) = std::sync::mpsc::channel();
        read.slice(..)
            .map_async(MapMode::Read, move |status| tx.send(status).unwrap());
        self.0.poll(PollType::Wait).unwrap();
        rx.recv().unwrap().unwrap();
        let words = if cancel_after_submit {
            Vec::new()
        } else {
            bytemuck::cast_slice(&read.slice(..).get_mapped_range()).to_vec()
        };
        read.unmap();
        (words, t.elapsed().as_secs_f64() * 1e6)
    }

    fn check(&self, case: &Value) {
        let shader = self.0.create_shader_module(ShaderModuleDescriptor {
            label: None,
            source: ShaderSource::Wgsl(case["shader"].as_str().unwrap().into()),
        });
        let direct = self.pipeline(&shader, "main");
        let reserve = self.pipeline(&shader, "reserve");
        let queued = self.pipeline(&shader, "queued");
        let points: Vec<_> = case["points"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|p| {
                [0, 1, 2]
                    .map(|i| (p[i].as_f64().unwrap() as f32).to_bits())
                    .into_iter()
                    .chain([0])
            })
            .collect();
        let n = points.len() as u32 / 4;
        let units = case["units"].as_u64().unwrap() as u32;
        let run = |available: Option<u32>, stopped: bool, cancel: bool, count: u32| {
            let input = self.buffer(
                &points
                    .iter()
                    .copied()
                    .cycle()
                    .take(4 * count as usize)
                    .collect::<Vec<_>>(),
                U::STORAGE,
            );
            let output = self.buffer(&vec![u32::MAX; count as usize], U::STORAGE | U::COPY_SRC);
            let mut enc = self.0.create_command_encoder(&Default::default());
            if let Some(limit) = available {
                let mut ctrl = [0; 64];
                ctrl[0] = count;
                ctrl[1] = limit;
                ctrl[32] = u32::from(stopped);
                let job = self.buffer(&ctrl, U::STORAGE | U::COPY_SRC);
                let args = self.buffer(&[0; 3], U::STORAGE | U::INDIRECT);
                self.pass(&mut enc, &reserve, &[(2, &job), (3, &args)], 1, None);
                self.pass(
                    &mut enc,
                    &queued,
                    &[(0, &input), (1, &output), (2, &job)],
                    0,
                    Some(&args),
                );
                self.finish(enc, &output, Some(&job), cancel)
            } else {
                self.pass(
                    &mut enc,
                    &direct,
                    &[(0, &input), (1, &output)],
                    count.div_ceil(64),
                    None,
                );
                self.finish(enc, &output, None, cancel)
            }
        };
        let mut submitted = 0;
        let mut sample = |limit: u32, before: bool, cancel: bool| {
            if before {
                return (0, None);
            }
            if limit < n * units {
                return ((limit / units + 1) * units, None);
            }
            submitted += 1;
            let (mut values, _) = run(Some(n * units), false, cancel, n);
            if values.is_empty() {
                return (n * units, None);
            }
            values.truncate(n as usize);
            (n * units, Some(values))
        };
        assert_eq!(sample(n * units, true, false), (0, None));
        assert_eq!(sample(65 * units - 1, false, false), (65 * units, None));
        assert_eq!(sample(n * units, false, true), (n * units, None));
        assert_eq!(submitted, 1);
        let (expected, _) = run(None, false, false, n);
        let mut max_error = 0f64;
        for (i, &word) in expected.iter().enumerate() {
            let error = (f64::from(f32::from_bits(word)) - case["ref"][i].as_f64().unwrap()).abs();
            assert!(error <= case["tol"].as_f64().unwrap());
            max_error = max_error.max(error);
        }
        for limit in [
            0,
            units - 1,
            units,
            64 * units - 1,
            64 * units,
            65 * units,
            n * units - 1,
            n * units,
            u32::MAX,
        ] {
            let (out, _) = run(Some(limit), false, false, n);
            let (values, ctrl) = out.split_at(n as usize);
            let k = n.min(limit / units);
            assert_eq!((ctrl[2], ctrl[3], ctrl[32]), (k, k * units, 0));
            assert_eq!(&values[..k as usize], &expected[..k as usize]);
            assert!(values[k as usize..].iter().all(|x| *x == u32::MAX));
        }
        let (out, _) = run(Some(u32::MAX), true, false, n);
        assert_eq!(out[n as usize + 32], 1);
        assert!(out[..n as usize].iter().all(|x| *x == u32::MAX));
        println!(
            "{} max deviation {max_error:e}, prefixes and stop passed",
            case["name"]
        );
        for path in [None, Some(u32::MAX)] {
            let mut samples = Vec::new();
            for _ in 0..12 {
                let (values, drain) = run(path, false, true, 65536);
                assert!(values.is_empty());
                samples.push(drain);
            }
            samples.remove(0);
            samples.sort_by(f64::total_cmp);
            println!(
                "indirect={} post-submit discard median {:.1} us",
                path.is_some(),
                samples[5]
            );
        }
    }

    fn scans(&self, data: &Value) {
        let shader = self.0.create_shader_module(ShaderModuleDescriptor {
            label: None,
            source: ShaderSource::Wgsl(data["prefix"].as_str().unwrap().into()),
        });
        let scan = self.pipeline(&shader, "prefix");
        for page in data["scans"].as_array().unwrap() {
            let costs: Vec<u32> = serde_json::from_value(page.clone()).unwrap();
            let input = self.buffer(&costs, U::STORAGE);
            // Neither flag value, so a word the pass leaves unwritten fails below.
            let output = self.buffer(&[u32::MAX; 256], U::STORAGE | U::COPY_SRC);
            let mut enc = self.0.create_command_encoder(&Default::default());
            self.pass(&mut enc, &scan, &[(0, &input), (1, &output)], 1, None);
            let (mask, _) = self.finish(enc, &output, None, false);
            let mut sum = 0u64;
            for (cost, flag) in costs[1..].iter().zip(mask) {
                sum += u64::from(*cost);
                assert_eq!(flag, u32::from(sum <= u64::from(costs[0])));
            }
        }
        println!("variable-cost pages passed");
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("expected generated vectors.json")?;
    let data: Value = serde_json::from_slice(&std::fs::read(path)?)?;
    let instance = Instance::new(&InstanceDescriptor {
        backends: Backends::VULKAN,
        ..Default::default()
    });
    let adapter = pollster::block_on(instance.request_adapter(&RequestAdapterOptions {
        power_preference: PowerPreference::HighPerformance,
        ..Default::default()
    }))?;
    let info = adapter.get_info();
    println!("{info:?}");
    if !matches!(
        info.device_type,
        DeviceType::DiscreteGpu | DeviceType::IntegratedGpu
    ) {
        return Err("no physical Vulkan GPU".into());
    }
    let (device, queue) = pollster::block_on(adapter.request_device(&DeviceDescriptor::default()))?;
    let host = Host(device, queue);
    for case in data["cases"].as_array().unwrap() {
        host.check(case);
    }
    host.scans(&data);
    Ok(())
}
