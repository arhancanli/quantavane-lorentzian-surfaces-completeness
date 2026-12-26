"""Exact symbolic checks of the identities used in "Completeness of closed Lorentzian surfaces and their wave operators".

The proofs of the paper are by hand and do not use this program. Every check is an identity between expressions in arbitrary
functions (sympy), in Part 2 for a polynomial in place of the circle map; the difference has to simplify to 0. The controls are deliberately wrong versions of some of the identities;
their difference must not be 0. The last line is "RESULT ALL CHECKS PASSED" or the number of failures (exit code 1).
"""
import sys
import sympy as sp

failures = 0


def zero(name, expr):
    global failures
    ok = sp.simplify(sp.expand(sp.together(expr))) == 0
    failures += not ok
    print(("ok       " if ok else "FAILED   ") + name)


def nonzero(name, expr):
    global failures
    ok = sp.simplify(sp.expand(sp.together(expr))) != 0
    failures += not ok
    print(("control  " if ok else "FAILED   ") + name)


I = sp.I
x, y, X, Y = sp.symbols("x y X Y", real=True)

print("Part 1. The frame U, V on the torus (Section 2)")
u1, u2, v1, v2, w1, w2, c0, u, r = [sp.Function(n)(x, y) for n in "u1 u2 v1 v2 w1 w2 c0 u r".split()]
det = u1 * v2 - u2 * v1
nu = 1 / det                                   # theta_U ^ theta_V = nu dx dy
d = sp.diff


def U(g):
    return u1 * d(g, x) + u2 * d(g, y)


def V(g):
    return v1 * d(g, x) + v2 * d(g, y)


def adj(a1, a2, g):                            # real formal adjoint of a1 d_x + a2 d_y for the density nu
    return -(d(nu * a1 * g, x) + d(nu * a2 * g, y)) / nu


b1, b2 = U(v1) - V(u1), U(v2) - V(u2)          # [U,V]
al = (b1 * v2 - b2 * v1) / det                 # [U,V] = al U + be V
be = (u1 * b2 - u2 * b1) / det
zero("V* = -V - al", adj(v1, v2, u) + V(u) + al * u)
zero("U* = -U + be", adj(u1, u2, u) + U(u) - be * u)
zero("V*U = U*V", adj(v1, v2, U(u)) - adj(u1, u2, V(u)))
# theta_V = (u1 dy - u2 dx)/det ; Lie derivative along U, applied to V: U(theta_V(V)) - theta_V([U,V]) = -be
zero("(L_U theta_V)(V) = -be", -(u1 * b2 - u2 * b1) / det + be)

W1, W2 = w1 * u1 + w2 * v1, w1 * u2 + w2 * v2
divW = (d(nu * W1, x) + d(nu * W2, y)) / nu


def P(g):
    return adj(v1, v2, U(g)) - I * (W1 * d(g, x) + W2 * d(g, y) + divW * g / 2) + c0 * g


def F1(g, s=1):
    h = U(g) + s * I * w2 * g
    return adj(v1, v2, h) - I * w1 * h


def F2(g):
    h = V(g) + I * w1 * g
    return adj(u1, u2, h) - I * w2 * h


def only_order_zero(e):
    e = sp.expand(sp.simplify(e))
    return all(sp.simplify(e.coeff(t)) == 0 for t in
               (d(u, x), d(u, y), d(u, x, 2), d(u, y, 2), d(u, x, y)))


r1, r2 = P(u) - F1(u), P(u) - F2(u)
for name, e in (("P - (V* - i w1)(U + i w2) has order 0", r1), ("P - (U* - i w2)(V + i w1) has order 0", r2)):
    ok = only_order_zero(e)
    failures += not ok
    print(("ok       " if ok else "FAILED   ") + name)
c1, c2 = [sp.simplify(e.doit().subs(u, 1).doit()) for e in (r1, r2)]
zero("the two functions of order 0 are complex conjugate", c2 - c1.subs(I, -I))
bad = only_order_zero(P(u) - F1(u, -1))
failures += bad
print(("FAILED   " if bad else "control  ") + "with U - i w2 the difference has order 1")

a, b = u1 * X + u2 * Y, v1 * X + v2 * Y       # xi(U), xi(V)
p = a * b + w1 * a + w2 * b
A, B = a + w2, b + w1


def flow(g):
    return d(g, x) * d(p, X) + d(g, y) * d(p, Y) - d(g, X) * d(p, x) - d(g, Y) * d(p, y)


rest = B * (U(w1) - V(w2) - al * w2 - be * w1) + V(w1 * w2)
zero("p = AB - w1 w2", p - (A * B - w1 * w2))
zero("equation for B' along the flow", flow(B) - (be * B ** 2 + al * A * B + rest))
nonzero("equation for B' with the wrong sign of al", flow(B) - (be * B ** 2 - al * A * B + rest))
zero("equation for (B/r)'", flow(B / r) - (B ** 2 * (be * r - U(r)) / r ** 2 - A * B * V(r) / r ** 2 + (al * A * B + rest) / r))

print("Part 2. Circle maps (Lemmas 6 and 7)")
t = sp.symbols("t", real=True)
f = t + t ** 2 / 5 - t ** 3 / 7                # any function will do: the identities are the chain rule
it = [t]
for k in range(3):
    it.append(sp.expand(f.subs(t, it[-1])))
q = 3
S = sum(d(it[k], t) for k in range(q))
zero("f*S = S + (f^q)' - 1", S.subs(t, f) * d(f, t) - (S + d(it[q], t) - 1))
nonzero("the same without the term -1", S.subs(t, f) * d(f, t) - (S + d(it[q], t)))
ratio = d(f, t, 2) / d(f, t)
for k in (2, 3):
    zero("(f^%d)'' as a sum over the orbit" % k,
         sp.cancel(d(it[k], t, 2) - d(it[k], t) * sum(ratio.subs(t, it[j]) * d(it[j], t) for j in range(k))))
z = sp.symbols("z", real=True)
R, rho = sp.Function("R"), sp.Function("rho")
arg = rho(R(y) - R(z))
zero("kernels: d_y J = L d_y", d(arg * d(R(z), z), y) + d(arg * d(R(y), y), z))
nonzero("d_y J - J d_y is not 0", d(arg * d(R(z), z), y) + d(arg * d(R(z), z), z))

print("Part 3. The circle (Section 5)")
aa, bb, cc, v, E = [sp.Function(n)(x) for n in "a b c v E".split()]
xi = sp.symbols("xi", real=True)


def Pc(g):
    return d(aa * d(g, x), x) - I * bb * d(g, x) - I / 2 * d(bb, x) * g + cc * g


pc = -aa * xi ** 2 + bb * xi
zero("x'^2 = b^2 - 4 a p", d(pc, xi) ** 2 - (bb ** 2 - 4 * aa * pc))
zero("P in the form used on the boundary of Z",
     Pc(v) - (d(aa * v, x, 2) - d(d(aa, x) * v, x) - I * d(bb * v, x) + I / 2 * d(bb, x) * v + cc * v))
lhs = sp.expand(Pc(v * sp.exp(I * E)).doit() * sp.exp(-I * E)).subs(d(E, x, 2), d(bb / aa, x)).subs(d(E, x), bb / aa)
rhs = d(aa * d(v, x), x) + I * bb * d(v, x) + I / 2 * d(bb, x) * v + cc * v
zero("P(v e^{iE}) for E' = b/a", lhs - rhs)
nonzero("the same with the sign of b not changed", lhs - Pc(v))

print("Part 4. The operator T + conj(T) on the sphere (Section 6)")
g = sp.Function("g")(x, y)
zz, zb = x + I * y, x - I * y


def dz(h):
    return (d(h, x) - I * d(h, y)) / 2


def dzb(h):
    return (d(h, x) + I * d(h, y)) / 2


def T(h):
    return dz(zz * dz(h))


def Tb(h):
    return dzb(zb * dzb(h))


zero("T conj(T) = conj(T) T", T(Tb(g)) - Tb(T(g)))
zero("T + conj(T) in real form", T(g) + Tb(g) - (d(x * d(g, x), x) - d(x * d(g, y), y) + d(y * d(g, y), x) + d(y * d(g, x), y)) / 2)
zero("z T = (z d_z)^2", zz * T(g) - zz * dz(zz * dz(g)))
rr = sp.symbols("rr", positive=True)
chi = sp.Function("chi")
tt = sp.log(x ** 2 + y ** 2) / 2
c_1, c_2 = [sp.Derivative(chi(rr), (rr, k)).subs(rr, tt) for k in (1, 2)]
zero("T(chi g) with chi = chi(ln|z|)", T(chi(tt) * g).doit() - (chi(tt) * T(g) + (c_1 * zz * dz(g) + c_2 * g / 4) / zz).doit())
s, sb = sp.symbols("s sb")
w = sp.Function("w")(s)


def D(h):                                      # d_z in the coordinate s = 1/z
    return -s ** 2 * d(h, s)


zero("T at infinity: d_s s^3 d_s + s", D(D(s * sb * w) / s) / (s * sb) - (d(s ** 3 * d(w, s), s) + s * w))
K = -(x * (X ** 2 - Y ** 2) + 2 * y * X * Y) / 2      # the principal symbol of T + conj(T)
at0 = {x: 0, y: 0, Y: 0}
for name, e in (("x' = 0", d(K, X)), ("y' = 0", d(K, Y)), ("xi' = xi^2/2", -d(K, x) - X ** 2 / 2), ("eta' = 0", -d(K, y))):
    zero("over 0, on eta = 0: " + name, e.subs(at0))
zero("determinant -(x^2+y^2)/4", sp.Matrix([[x, y], [y, -x]]).det() / 4 + (x ** 2 + y ** 2) / 4)

if failures:
    print("RESULT %d FAILURES" % failures)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")
