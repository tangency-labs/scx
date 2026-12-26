// The compiler emits a general field. March at fixed intervals, never by field value.
struct Camera {
    eye: vec4f, right: vec4f, up: vec4f, center: vec4f,
    settings: vec4f,
}
@group(0) @binding(4) var<uniform> cam: Camera;
@vertex fn screen(@builtin(vertex_index) i:u32)->@builtin(position) vec4f {
    return vec4f(f32((i<<1u)&2u)*2.-1., f32(i&2u)*2.-1.,0.,1.);
}
fn density(p:vec3f)->f32 {
    return max(field(p),p.y-cam.settings.x);
}
@fragment fn shade(@builtin(position) frag:vec4f)->@location(0) vec4f {
    let uv=(frag.xy-cam.settings.yz*.5)/cam.settings.z;
    let radius=cam.center.w;
    let forward=-cam.eye.xyz;
    let base=cam.center.xyz + (cam.right.xyz*uv.x-cam.up.xyz*uv.y)*cam.eye.w;
    let offset=base-cam.center.xyz;
    let chord=radius*radius-dot(offset,offset);
    if(chord<=0.){discard;}
    let extent=sqrt(chord);
    var lo=-extent;
    var hi=lo;
    let steps=u32(cam.right.w);
    var hit=false;
    var closest=0.;
    var best=1e30;
    for(var i=0u;i<=steps;i++){
        hi=extent*(2.*f32(i)/f32(steps)-1.);
        let v=density(base+hi*forward);
        if(v<best){best=v;closest=hi;}
        if(v<=0.){ hit=true; break; }
        lo=hi;
    }
    if(invalid_sample){return vec4f(1.,.1,.5,1.);}
    // Recover near-silhouette hits between samples around a local minimum.
    if(!hit && best<radius*8./f32(steps)){
        let span=2.*extent/f32(steps);
        lo=closest-span;
        var left=lo;
        var right=closest+span;
        for(var i=0;i<9;i++){
            let a=mix(left,right,.333333);
            let b=mix(left,right,.666667);
            if(density(base+a*forward)<density(base+b*forward)){right=b;}else{left=a;}
        }
        hi=.5*(left+right);
        hit=density(base+hi*forward)<=0.;
    }
    if(invalid_sample){return vec4f(1.,.1,.5,1.);}
    if(!hit){discard;}
    for(var j=0;j<9;j++){
        let mid=.5*(lo+hi);
        if(density(base+mid*forward)>0.){lo=mid;}else{hi=mid;}
    }
    let p=base+hi*forward;
    let h=radius*.0004;
    let dx=vec3f(h,0.,0.);
    let g=vec3f(density(p+dx)-density(p-dx),density(p+dx.yxz)-density(p-dx.yxz),
                density(p+dx.zyx)-density(p-dx.zyx));
    if(invalid_sample || dot(g,g)==0.){ return vec4f(1.,.1,.5,1.); }
    let n=normalize(g);
    let light=normalize(vec3f(-.55,-.4,.85));
    let diffuse=.5+.5*dot(n,light);
    let rim=pow(1.-clamp(dot(n,-forward),0.,1.),3.);
    let reflected=reflect(forward,n);
    let sheen=pow(max(dot(reflected,light),0.),18.);
    let strip=smoothstep(.55,1.,cos(11.*reflected.x+reflected.z));
    var color=mix(vec3f(.055,.19,.24),vec3f(.63,.94,.9),diffuse*diffuse)
        + vec3f(.39,.58,.58)*rim + vec3f(.18)*strip + vec3f(.4,.31,.21)*sheen;
    if(cam.up.w>0.){
        let grid=abs(fract(p.xy/radius*8.+.5)-.5);
        color*=.74+.26*smoothstep(.005,.024,min(grid.x,grid.y));
    }
    if(abs(p.y-cam.settings.x)<h){
        color=vec3f(1.,.6,.18)*(.8+.2*smoothstep(.12,.17,fract((p.x+p.z)/radius*38.)));
    }
    return vec4f(color,1.);
}
