# Written for solidcorex. Apache-2.0.
"""Negate each obligation. Accept only UNSAT, never timeout or unknown."""
from z3 import (And, Or, Not, If, Abs, SolverFor, Float64, BitVecs, BitVecVal,
                fpBVToFP, fpIsInf, fpIsNaN, fpIsZero, fpLT, Ints, Reals, unsat)


def prove(name, assumptions, claim, logic="QF_NRA"):
    solver = SolverFor(logic)
    solver.set(timeout=30000)
    solver.add(*assumptions, Not(claim))
    outcome = solver.check()
    if outcome != unsat:
        reason = solver.reason_unknown() if str(outcome) == "unknown" else solver.model()
        raise RuntimeError(f"{name} failed: {reason}")
    print("UNSAT", name)


# Exact bit model of the IEEE successor operation for finite arguments.
# Both signed zeroes must map to the smallest positive subnormal.
bits, other = BitVecs("bits other", 64)
x64, y64 = [fpBVToFP(v, Float64()) for v in (bits, other)]
finite = [Not(fpIsNaN(x64)), Not(fpIsInf(x64))]
for up in (True, False):
    sign = BitVecVal(0 if up else 1 << 63, 64)
    # Reverse the sign bit before and after the successor for next_down.
    raw = bits ^ sign
    step = If(fpIsZero(x64), BitVecVal(1, 64), If(raw < 0, raw - 1, raw + 1))
    neighbour = fpBVToFP(step ^ sign, Float64())
    low, high = (x64, neighbour) if up else (neighbour, x64)
    prove("successor" if up else "predecessor", finite,
          And(fpLT(low, high), Not(And(fpLT(low, y64), fpLT(y64, high)))), "QF_FP")

# A nearest rounding cannot lie farther from the exact result than either
# finite neighbour. This also handles exact halfway cases, regardless of tie.
l, r, h, exact = Reals("l r h exact")
prove("nearest enclosure", [l < r, r < h,
      (exact-r)**2 <= (exact-l)**2, (exact-r)**2 <= (exact-h)**2],
      And(l <= exact, exact <= h))

a, b, c, d, x, y = Reals("a b c d x y")
box = [a <= x, x <= b, c <= y, y <= d]
def enclosed(value, lo, hi):
    return And(lo <= value, value <= hi)


def hull(value, corners):
    return And(Or(*[p <= value for p in corners]), Or(*[p >= value for p in corners]))


def lower(v, w):
    return If(v <= w, v, w)


def upper(v, w):
    return If(v >= w, v, w)


prove("add", box, enclosed(x+y, a+c, b+d))
prove("subtract", box, enclosed(x-y, a-d, b-c))
prove("multiply", box, hull(x*y, [a*c, a*d, b*c, b*d]))
prove("divide", box + [Or(c > 0, d < 0)], hull(x/y, [a/c, a/d, b/c, b/d]))
prove("union", box, enclosed(lower(x,y), lower(a,c), lower(b,d)))
prove("intersection", box, enclosed(upper(x,y), upper(a,c), upper(b,d)))
prove("difference", box, enclosed(upper(x,-y), upper(a,-d), upper(b,-c)))
prove("absolute", box, enclosed(Abs(x), upper(0,upper(a,-b)), upper(-a,b)))
prove("square", box, enclosed(x*x, upper(0,upper(a,-b))**2, upper(-a,b)**2))
prove("sqrt monotonicity", [a>=0,b>=0,a*a<=b*b],a<=b)
prove("strict cell pruning", box+[Or(a>0,b<0)], x!=0)
prove("strict interior", box+[b<0], x<0)

# Wing station for the zero-twist winner. Derive the section inequalities
# directly from the normalized coordinate and show their exact extent.
t, chord, u, z = Reals("t chord u z")
section = [0<=t,t<=1,chord==100-80*t, u*chord==2*(x-65*t)-chord]
height = 3*chord*(1-u*u)/50
prove("wing chord", section, enclosed(chord,20,100))
prove("wing section", section+[Abs(z)<=height],
      And(enclosed(x,65*t,65*t+chord),Abs(z)<=6))
prove("separated pair", box + [Or(a>0,c>0)], Not(And(x<=0,y<=0)))
prove("overlap witness", box + [b<0,d<0], And(x<0,y<0))
m = Reals("m")[0]
prove("subdivision covers parent", box+[a<m,m<b],
      Or(enclosed(x,a,m),enclosed(x,m,b)))
prove("partition volume", [a<=m,m<=b,c>=0,d>=0],
      (m-a)*c*d+(b-m)*c*d==(b-a)*c*d)
distance, gap, stock = Reals("distance gap stock")
prove("raw distance cut", [upper(stock, gap-distance)<=0], distance>=gap)
implied = [Or(x>0,distance>=a), Or(y>0,distance>=b)]
prove("clearance union", implied+[lower(x,y)<=0], distance>=lower(a,b))
prove("clearance intersection", implied+[upper(x,y)<=0], distance>=upper(a,b))
prove("clearance retained after cut", implied+[upper(x,-y)<=0], distance>=a)

# queue.wgsl reserves a contiguous prefix of one chunk. Division precedes
# multiplication. Model u32 values as integers and prove intermediate ranges.
count, available, units = Ints("count available units")
chunk = [0 <= count, count <= 65536, 0 <= available, available < 2**32,
         1 <= units, units <= 2048]
cutoff = If(count <= available / units, count, available / units)
spent = cutoff * units
prove("chunk affordability and u32 safety", chunk,
      And(0 <= cutoff, cutoff <= count, 0 <= spent, spent <= available,
          spent <= 2**27), "QF_NIA")
prove("maximal affordable prefix", chunk,
      Or(cutoff == count, (cutoff + 1) * units > available), "QF_NIA")
n = Ints("n")[0]
groups = n / 64 + If(n % 64 == 0, 0, 1)
prove("dispatch coverage and tail", [0 <= n, n <= 65536],
      And(groups <= 1024, n <= 64 * groups, 64 * groups < n + 64), "QF_LIA")

# Host preflight for nonempty requests. A saturated u64 limit is the
# unlimited sentinel. A previously overdrawn budget refuses the first item.
used, limit, requested, cost = Ints("used limit requested cost")
maximum = 2**64 - 1
host = [0 <= used, used <= maximum, 0 <= limit, limit <= maximum,
        1 <= requested, requested <= maximum, 1 <= cost, cost < 2**32]
remaining = If(used <= limit, limit - used, 0)
attempts = If(requested <= remaining / cost, requested, remaining / cost + 1)
# min(requested, saturating_add(q,1)) is identical since requested <= MAX.
total = used + attempts * cost
recorded = If(total <= maximum, total, maximum)
prove("host admission and u64 saturation", host,
      (recorded <= limit) == Or(limit == maximum, used + requested * cost <= limit),
      "QF_NIA")
prove("first refused point in logical order", host + [recorded > limit],
      And(attempts >= 1, attempts <= requested,
          Or(attempts == 1, used + (attempts-1)*cost <= limit)), "QF_NIA")
