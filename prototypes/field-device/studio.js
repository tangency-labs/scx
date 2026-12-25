const $ = id => document.getElementById(id);
let failed=false;
function fail(e) {
  failed=true;
  $("problem").hidden=false;
  $("problem").textContent=String(e.message ?? e);
  $("status").textContent="Preview unavailable";
  $("check").disabled=true;
}
async function studio(){
  const adapter=await navigator.gpu?.requestAdapter({powerPreference:"high-performance"});
  if(!adapter || adapter.info.isFallbackAdapter)
    throw Error("A hardware WebGPU adapter is required. Open in Chrome or Edge with hardware acceleration enabled.");
  const device=await adapter.requestDevice();
  device.lost.then(info=>fail("Device lost. "+info.message));
  device.onuncapturederror=e=>fail(e.error);
  $("status").textContent="●  WebGPU   /   "+[adapter.info.vendor,adapter.info.architecture].join(" ");
  const canvas=document.querySelector("canvas"), ctx=canvas.getContext("webgpu");
  const format=navigator.gpu.getPreferredCanvasFormat();
  ctx.configure({device,format,alphaMode:"premultiplied"});
  const camera=device.createBuffer({size:80, usage:GPUBufferUsage.UNIFORM|GPUBufferUsage.COPY_DST});
  const scenes=await Promise.all(vectors.cases.slice(0,2).map(async c=>{
    const module=device.createShaderModule({code:c.shader+"\n"+surface});
    const diagnostics=await module.getCompilationInfo();
    const errors=diagnostics.messages.filter(m=>m.type==="error");
    if(errors.length)throw Error(errors.map(m=>m.lineNum+" "+m.message).join("\n"));
    const pipeline=await device.createRenderPipelineAsync({
      layout:"auto",vertex:{module,entryPoint:"screen"},
      fragment:{module,entryPoint:"shade",targets:[{format}]}
    });
    const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),
      entries:[{binding:4,resource:{buffer:camera}}]});
    return {pipeline,group,...c};
  }));
  let yaw,pitch,zoom,drag,scheduled=false;
  function draw(){
    if(scheduled)return;
    scheduled=true;
    requestAnimationFrame(()=>{
      scheduled=false;
      const scale=Math.min(devicePixelRatio,1800/Math.max(canvas.clientWidth,canvas.clientHeight,1));
      const w=Math.max(1,Math.round(canvas.clientWidth*scale));
      const h=Math.max(1,Math.round(canvas.clientHeight*scale));
      if(canvas.width!==w || canvas.height!==h){canvas.width=w;canvas.height=h;}
      const scene=scenes[$("fixture").selectedIndex];
      const {radius:r,center,pipeline,group}=scene;
      const cp=Math.cos(pitch),sp=Math.sin(pitch),cy=Math.cos(yaw),sy=Math.sin(yaw);
      const cut=Number($("cut").value);
      const y=center[1]+cut*r/100;
      $("value").textContent=cut===100?"Off":y.toFixed(2)+" mm";
      const samples=Number($("quality").value);
      device.queue.writeBuffer(camera,0,new Float32Array([
        cp*cy,cp*sy,sp,r*2.08*Math.max(1,h/w)/zoom,
        -sy,cy,0,samples,-sp*cy,-sp*sy,cp,Number($("grid").checked),
        ...center,r,y,w,h,0]));
      const enc=device.createCommandEncoder();
      const pass=enc.beginRenderPass({colorAttachments:[{
        view:ctx.getCurrentTexture().createView(),clearValue:[0,0,0,0],loadOp:"clear",storeOp:"store"
      }]});
      pass.setPipeline(pipeline);
      pass.setBindGroup(0,group);
      pass.draw(3);
      pass.end();
      device.queue.submit([enc.finish()]);
      $("stats").textContent=w+" × "+h+" px   /   "+samples+" samples per ray   /   "+scene.units+" units per point";
      $("name").textContent=scene.name;
      $("kind").textContent=cut===100?"Implicit surface":"Section preview";
      window.rendered=true;
    });
  }
  function reset(){yaw=2.28;pitch=.76;zoom=1.12;draw();}
  $("iso").onclick=reset;
  $("top").onclick=()=>{yaw=Math.PI;pitch=Math.PI/2;zoom=1;draw();};
  $("edge").onclick=()=>{yaw=Math.PI/2;pitch=0;zoom=1.36;draw();};
  $("fixture").onchange=()=>{$("cut").value=100;reset();};
  for(const id of ["grid","quality","cut"])$(id).oninput=draw;
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,yaw,pitch];};
  canvas.onpointermove=e=>{
    if(!drag)return;
    yaw=drag[2]-(e.clientX-drag[0])*.009;
    pitch=Math.max(-1.57,Math.min(1.57,drag[3]+(e.clientY-drag[1])*.009));
    draw();
  };
  canvas.onlostpointercapture=()=>{drag=null;};
  canvas.onwheel=e=>{e.preventDefault();zoom=Math.min(5,Math.max(.45,zoom*Math.exp(-e.deltaY*.001)));draw();};
  canvas.ondblclick=reset;
  new ResizeObserver(draw).observe(canvas);
  $("check").disabled=failed;
  $("check").onclick=async()=>{
    $("check").disabled=true;
    $("report").textContent="Running device checks…";
    try{
      const results=await probe(device,vectors);
      if(failed) return;
      $("report").textContent="✓  3 fields · 24 prefix pages\nMax absolute deviation\n"+
        results.report.map(r=>r.fixture+"  "+r.error.toExponential(2)).join("\n");
      window.probeResult=results;
    }catch(e){$("report").textContent="Failed · "+e.message;console.error(e);}
    finally{$("check").disabled=failed;}
  };
  reset();
}
studio().catch(fail);
