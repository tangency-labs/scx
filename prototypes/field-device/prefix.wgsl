// Written for SCX. One bounded queue page, up to 256 variable-cost jobs.
// u32 saturation alone would admit overflow when the limit is UINT_MAX.
// Each inclusive sum therefore carries an explicit overflow flag.
@group(0) @binding(0) var<storage,read> costs: array<u32>;
@group(0) @binding(1) var<storage,read_write> result: array<u32>;
var<workgroup> scan: array<vec2u,256>;
@compute @workgroup_size(256)
fn prefix(@builtin(local_invocation_index) i:u32) {
    scan[i]=vec2u(costs[i+1u],0u);
    workgroupBarrier();
    for(var stride=1u;stride<256u;stride*=2u) {
        var v=scan[i];
        if(i>=stride){
            let left=scan[i-stride];
            let total=v.x+left.x;
            v=vec2u(total,v.y|left.y|u32(total<v.x));
        }
        workgroupBarrier();
        scan[i]=v;
        workgroupBarrier();
    }
    let sum=scan[i];
    result[i]=select(0u,1u,sum.y==0u && sum.x<=costs[0]);
}
