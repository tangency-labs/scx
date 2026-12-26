// Test the generated compute entry points independently of the viewer.
async function probe(device, data) {
  const u = GPUBufferUsage, q = device.queue;
  const report = [];
  function check(ok, message) { if (!ok) throw Error(message); }
  function buffer(size, usage, initial) {
    const b = device.createBuffer({size, usage: usage | u.COPY_DST});
    if (initial) q.writeBuffer(b, 0, initial);
    return b;
  }
  const pipeline = (module, entryPoint) => device.createComputePipelineAsync({
    layout: "auto", compute: {module, entryPoint}
  });
  function pass(enc, pipeline, entries, groups) {
    const group = device.createBindGroup({
      layout: pipeline.getBindGroupLayout(0),
      entries: entries.map(([binding, buffer]) => ({binding, resource: {buffer}}))
    });
    const p = enc.beginComputePass();
    p.setPipeline(pipeline);
    p.setBindGroup(0, group);
    if (typeof groups === "number") p.dispatchWorkgroups(groups);
    else p.dispatchWorkgroupsIndirect(groups, 0);
    p.end();
  }
  async function read(enc, output, job, cancel) {
    const staging = device.createBuffer({
      size: output.size + (job ? 256 : 0), usage: u.MAP_READ | u.COPY_DST
    });
    enc.copyBufferToBuffer(output, 0, staging, 0, output.size);
    if (job) enc.copyBufferToBuffer(job, 0, staging, output.size, 256);
    q.submit([enc.finish()]);
    const start = performance.now();
    await staging.mapAsync(GPUMapMode.READ);
    const words = cancel ? null : new Uint32Array(staging.getMappedRange().slice(0));
    staging.unmap();
    staging.destroy();
    return {words, drain: performance.now() - start};
  }
  for (const c of data.cases) {
    const module = device.createShaderModule({code: c.shader});
    const [direct, reserve, queued] = await Promise.all(
      ["main", "reserve", "queued"].map(name => pipeline(module, name)));
    const n = c.points.length, units = c.units;
    const packed = new Float32Array(65536 * 4);
    for (let i = 0; i < 65536; i++) packed.set(c.points[i % n], i * 4);
    let submitted = 0;
    async function run(limit, stop = false, cancel = false, count = n) {
      const enc = device.createCommandEncoder();
      const input = buffer(count*16, u.STORAGE, packed.subarray(0, 4*count));
      const output = buffer(count*4, u.STORAGE|u.COPY_SRC, new Uint32Array(count).fill(0xffffffff));
      let job, args;
      if (limit === null) pass(enc, direct, [[0,input],[1,output]], Math.ceil(count/64));
      else {
        const control = new Uint32Array(64);
        control.set([count, limit]);
        control[32] = Number(stop);
        job = buffer(256, u.STORAGE|u.COPY_SRC, control);
        args = buffer(12, u.STORAGE|u.INDIRECT);
        pass(enc, reserve, [[2,job],[3,args]], 1);
        pass(enc, queued, [[0,input],[1,output],[2,job]], args);
      }
      submitted++;
      try { return await read(enc, output, job, cancel); }
      finally { for (const b of [input, output, job, args]) b?.destroy(); }
    }
    // Request cancellation before admission or immediately after submission.
    // A cancelled job never publishes a partial result or restores its charge.
    async function sample(limit, when) {
      if (when === "before") return {used:0, values:null};
      if (limit < n*units) return {used:(Math.floor(limit/units)+1)*units, values:null};
      const {words} = await run(n*units,false,when === "submitted");
      return {used:n*units, values:words?.slice(0,n) ?? null};
    }
    const before = await sample(n*units,"before");
    const short = await sample(65*units-1);
    check(!submitted && before.used===0 && !before.values && short.used===65*units && !short.values, "admission");
    const cancelled = await sample(n*units,"submitted");
    check(cancelled.used===n*units && !cancelled.values, "cancelled reservation");
    const {words} = await run(null);
    const samples = new Float32Array(words.buffer);
    const error = Math.max(...Array.from(samples,(x,i) => Math.abs(x-c.ref[i])));
    check(error <= c.tol, c.name+" deviation "+error);
    for (const limit of [0, units-1, units, units*64-1, units*64, units*65, units*n-1, units*n, 0xffffffff]) {
      const k = Math.min(n, Math.floor(limit/units));
      const {words: out} = await run(limit);
      check(out[n+2] === k && out[n+3] === k*units && !out[n+32], "reservation");
      check(out.subarray(0,n).every((x,i) => x === (i<k ? words[i] : 0xffffffff)), "prefix");
    }
    const {words: stopped} = await run(n*units, true);
    check(stopped[n+32] === 1 && stopped.subarray(0,n).every(x => x===0xffffffff), "stop");
    const timings = {};
    for (const path of [null, 0xffffffff]) {
      const ms = [];
      for (let i=0; i<12; ++i) {
        const result = await run(path, false, true, 65536);
        check(result.words === null, "cancel published output");
        if (i) ms.push(result.drain);
      }
      timings[path === null ? "directMs" : "queuedMs"] = ms.sort((a,b) => a-b)[5];
    }
    check(submitted === 36, "job count");
    report.push({fixture:c.name, error, ...timings});
  }
  const prefix = await pipeline(device.createShaderModule({code:data.prefix}),"prefix");
  for (const costs of data.scans) {
    const input = buffer(257*4, u.STORAGE, new Uint32Array(costs));
    // Neither flag value, so a word the pass leaves unwritten fails below.
    const output = buffer(256*4, u.STORAGE|u.COPY_SRC, new Uint32Array(256).fill(0xffffffff));
    const enc = device.createCommandEncoder();
    pass(enc, prefix, [[0,input],[1,output]], 1);
    const {words} = await read(enc, output);
    input.destroy();
    output.destroy();
    let sum=0;
    words.forEach((word,i) => {
      sum += costs[i+1];
      check(word === Number(sum<=costs[0]), "prefix scan overflow or ordering");
    });
  }
  return {report, pages:data.scans.length};
}
