"""Floating-point diagnostics for circle.md. The analytic proof uses none of these tests."""
from cmath import exp as cexp, phase
from math import pi, sin, cos, tan, atan, tanh, atanh, exp, fsum, sqrt, sinh, cosh


def split(d, eta):
    k = tanh(eta/2)
    a, b = 0., pi/(2*d)
    for _ in range(65):
        u = (a+b)/2
        if cos(d*u)**2-d*sin(u)**2 > (d-1)*k*k/(1-k*k):
            a = u
        else:
            b = u
    c = [2*atan(k*tan(d*u))]+[2*atan(k/tan(u))]*d
    b = [eta*sin(x)/pi/(cosh(eta)-cos(x)) for x in c]
    g = [eta**2*sin(x)*sinh(eta)/pi/(cosh(eta)-cos(x))**2 for x in c]
    h = [2/pi*atan(tan(x/2)/k) for x in c]
    assert abs(sum(h)-d) < 1e-13
    return c, b, g, h, u


def curve(d, eta):
    r = exp(-eta)
    c, b, g, h, u = split(d, eta)
    delta = c[0]+c[1]
    def D(z):
        return (r+z)/(1+r*z)
    def arc(v):
        return abs(phase(D(-cexp(2j*v))/D(cexp(2j*d*v))))
    for m in range(2001):
        assert arc((m/2000-.5)*pi/d) >= delta-1e-12
    assert abs(arc(u)-delta) < 1e-12
    for angle in c[:2]:
        # Reconstruct the three derivative claims from the power series.
        p = angle/pi
        dp = 0.
        ddp = 0.
        for n in range(1, int(57/eta)+1):
            val = 2*sin(n*angle)/pi*r**n
            p += val/n
            dp += val*eta
            ddp += val*eta**2*n
        j = c.index(angle)
        assert abs(p-h[j]) < 1e-11 and abs(dp-b[j]) < 1e-11 and abs(ddp-g[j]) < 1e-11


def coeffs(N, eta, c, h, A):
    # Coefficients of f(i+w)/f(i), as a series in z=exp(i*eta*w).
    # d(log f(i+w))/d(log z) has coefficients B[n].
    r = exp(-eta)
    B = [2*r**(2*n)+2*A*r**n*sin(n*c)/pi for n in range(N+1)]
    a = [(1-r*r)**2*exp(A*(c/pi-h))]
    for n in range(1, N+1):
        a.append(fsum(B[k]*a[n-k] for k in range(1, n+1))/n)
    return a


def conv(a, b):
    return [fsum(a[j]*b[n-j] for j in range(n+1)) for n in range(len(a))]


def test(d, eta, N):
    c, beta, gamma, h, u = split(d, eta)
    T = N*eta
    A = T/sum(beta)
    h0, h1 = [coeffs(N, eta, c[j], h[j], A) for j in (0,1)]
    f, w = h0, list(map(abs, h0))
    h1a = list(map(abs, h1))
    for _ in range(d-1):
        f, w = conv(f, h1), conv(w, h1a)
    # Sum on the total-degree slice, reserving one signal for drift.
    z = [f[N-i]*h1[i] for i in range(N+1)]
    F = fsum(z)
    W = fsum(w[N-i]*h1a[i] for i in range(N+1))
    pred = eta/sqrt(T)/sqrt(2*pi*sum(gamma)/sum(beta))
    assert W+1e-15 >= abs(F)
    assert W > 0 and (F/W)**2 >= .5
    print(f"{d:2d} {eta:10.7f} {N:5d} {T:8.3f} {W/pred:12.8f} {F/pred:12.8f} {(F/W)**2:13.9f}", end="")
    if T < 20:
        delta = c[0]+c[1]
        limit = ((1+exp(-eta))**2)**d * (1-exp(-2*eta))
        peak = 0.
        for j in range(80):
            t = delta+(pi-delta)*j/79
            val = abs(sum(x*cexp(1j*m*t) for m,x in enumerate(z)))
            peak = max(peak, val)
        # R/R(i) has supremum (1+r)^2 and mean modulus 1-r^2.
        assert peak*exp(T) <= limit+1e-7
        print(f" {peak*exp(T)/limit:14.8f}")
    else:
        print("              -")


if __name__ == "__main__":
    for d in [1, 2, 3, 5, 10]:
        for scale in [1., .4, .15]:
            curve(d, scale*2*atanh(tan(pi/(4*d))/4))
    print("15 parameter sets passed the boundary and Fourier series checks.")
    print(" d        eta     N        T    W / asymp    F / asymp    P0(silent)   peak / bound")
    for d in [1, 2, 3, 5]:
        eta_star = 2*atanh(tan(pi/(4*d))/4)
        for T in [12, 32, 80]:
            test(d, eta_star, round(T/eta_star))
    for n in [160, 360, 810, 1440]:
        test(3, 1.5/sqrt(n), n)
