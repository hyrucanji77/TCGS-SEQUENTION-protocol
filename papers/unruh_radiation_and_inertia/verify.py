"""Reproduce the coefficients and illustrative calculations in the accompanying article.
Python 3, NumPy and SciPy. No external data files or network requests.
"""
from math import pi, sqrt, erfc, isclose
import numpy as np
from scipy.special import airy, ai_zeros
from scipy.integrate import quad

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled to verify the calculations.")

# SI. CODATA 2022 central value for G, exact SI h, c, k_B and standard gravity.
h, c, k, G = 6.62607015e-34, 299792458., 1.380649e-23, 6.67430e-11
hbar = h/(2*pi)
lp, mp = sqrt(hbar*G/c**3), sqrt(hbar*c/G)
t0 = lp/(2*c)
a1 = 2*pi*c*k/hbar
def close(x,y,tol=2.e-10):
    assert isclose(x,y,rel_tol=tol,abs_tol=0.0), (x,y)
print("Planck length, Planck mass, half crossing time, acceleration at 1 K")
print(lp,mp,t0,a1)
print("Pressure coefficients, transcript coefficient:",pi**3/12,pi**3/24,1)
print("Planck mass in electron masses",mp/9.1093837139e-31)
print("a, L_a, T_U, impulse scale, F_star, epsilon, tau0/tau_T, P A/F_star, P A, Delta T_U (for d=lp)")
for a in (1.,9.80665,1.e20,a1):
    L, T = c*c/a,a/a1
    p = hbar/(2*L)
    F = p/t0
    r = lp/L
    pressure = pi**2/45*(k*T)**4/(hbar*c)**3
    ratio = pressure*lp**2/F
    close(F,mp*a)
    close(F,2*pi*k*T/lp)
    close(ratio,r**3/(720*pi**2))
    close(t0*k*T/hbar,r/(4*pi))
    print(*(f"{x:.9e}" for x in (a,L,T,p,F,r,t0*k*T/hbar,ratio,pressure*lp**2,T*r/(1-r*r/4))))
print("Gaussian probability below lower edge:",0.5*erfc(1/sqrt(2)))
z = -ai_zeros(1)[0][0]
B = 2*z**1.5/(3*sqrt(3))
print("First positive root of Ai(-z), B, 2B:",z,B,2*B)
def integral(fun):
    return quad(fun,0,40,epsabs=1.e-13,epsrel=1.e-12)[0]
norm = integral(lambda x: airy(x-z)[0]**2)
mean = integral(lambda x: x*airy(x-z)[0]**2)/norm
second = integral(lambda x: x*x*airy(x-z)[0]**2)/norm
grad = integral(lambda x: airy(x-z)[1]**2)/norm
close(grad,z/3)
close(mean,2*z/3)
close(mean*sqrt(grad),B)
close(sqrt(second-mean**2)/mean,1/sqrt(5))
print("Airy mean, relative width, kinetic integral:",mean,sqrt(second-mean**2)/mean,grad)
# Dimensionless force with the same variance for opposite constant forces, in units hbar=1.
x = np.linspace(-12,12,24001)
dx = x[1]-x[0]
psi = (2*pi)**(-0.25)*np.exp(-x*x/4)
freq = 2*pi*np.fft.fftfreq(len(x),dx)
for kick in (-2.,0.,2.):
    state = psi*np.exp(1j*kick*x)
    pdf = abs(np.fft.fft(state))**2
    pdf /= pdf.sum()
    mu = pdf@freq
    sd = sqrt(pdf@((freq-mu)**2))
    assert abs(mu-kick)<1.e-9
    close(sd,0.5)
    print("Impulse, momentum mean, spread:",kick,mu,sd)

# Kinematics of the circular comparison, using the ring-average radius.
mass_electron = 9.1093837139e-31
joule_per_eV = 1.602176634e-19
gamma = 45.5e9 * joule_per_eV / (mass_electron*c*c)
a_ring = (gamma**2-1)*c**2/(27000/(2*pi))
print("Illustrative circular acceleration:",a_ring)
close(a_ring,1.66e23,0.005)
print("Inverse assigned duration:",1/t0)
# Additional checks for the revised article.
# At fixed beam energy a_prop is proportional to the inverse bend radius.
rho_lep, geometric_lep = 3026.42, 4242.9
a_bend = (gamma**2-1)*c**2/rho_lep
a_geom = (gamma**2-1)*c**2/geometric_lep
print("LEP a_bend, a_geom, bend/geometric, bend/27 km example:",
      a_bend, a_geom, a_bend/a_geom, a_bend/a_ring)
close(a_bend, 2.35448e23, 1.e-5)
close(a_bend/a_geom, geometric_lep/rho_lep)
close(a_bend/a_ring, (27000/(2*pi))/rho_lep)

# Earlier printed pressure prescriptions use the same angular integration.
# The rear denominator in the integrand changes from 4 to 8.
angular = quad(lambda theta: np.cos(theta)**2, 0, pi/2)[0]
for denom in (4,8):
    coeff = 2*pi*angular*(2*pi)/(3*denom)
    close(coeff, pi**3/(3*denom))
    print("Rear denominator, mass coefficient and mass in kg:",denom, coeff, coeff*mp)
# Per unit isotropic full-sphere energy density incident from one side.
p_abs = 0.5*quad(lambda u: u*u, 0, 1)[0]
close(p_abs, 1/6)
close(2*p_abs, 1/3)
print("Incident absorption and perfect reflection P/u:",p_abs,2*p_abs)

# Eq. (70) away from the pole. x = drive frequency / internal frequency.
for freq_ratio in [0.5,1.01,2.0,50.0]:
    added_over_mu = 1/(1-freq_ratio**2)
    assert (added_over_mu<0) == (freq_ratio>1)
    print("Frequency ratio and added coefficient / mu:",freq_ratio,added_over_mu)

# Prop. 3 and the sharp constrained infimum. The coordinate y is that of
# the dimensionless quantum bouncer. A linear cutoff separates the supports.
def part_integral(f, a, b):
    # Split the large interval so the Airy mass near the origin is resolved.
    pts = [p for p in (1.,3.,6.,10.,16.,25.,40.) if a<p<b]
    return quad(f, a, b, epsabs=2.e-13, epsrel=2.e-13, points=pts)[0]

def core_moments(R):
    hi = R/2
    lo = hi-1
    def moment(y, n):
        ai, aip = airy(y-z)[:2]
        cut, cp = (1.,0.) if y<lo else (hi-y,-1.)
        if n==-1:
            return (cp*ai+cut*aip)**2
        return y**n*(cut*ai)**2
    def calc(n):
        return sum(part_integral(lambda y: moment(y,n),a,b)
                   for a,b in ((0.,lo),(lo,hi)))
    norm_r = calc(0)
    return tuple(calc(n)/norm_r for n in (1,2,-1))

bump_v = 1/3-2/pi**2
bump_t = pi**2/4
def bump(s):
    return np.cos(pi*s/2)
close(part_integral(lambda s: bump(s)**2,-1,1),1)
close(part_integral(lambda s: s*s*bump(s)**2,-1,1),bump_v)
close(part_integral(lambda s: (pi/2*np.sin(pi*s/2))**2,-1,1),bump_t)

def constrained(R):
    m,q,t = core_moments(R)
    delta = 2*m*m-q
    d = R-m
    A = R**2+bump_v-q-4*m*d
    # Rationalized small root. The second moment equals twice the squared mean.
    eps = 2*delta/(A+sqrt(A*A-8*d*d*delta))
    assert 0 < eps < 1
    M = m+eps*d
    Q = (1-eps)*q + eps*(R*R+bump_v)
    K = (1-eps)*t + eps*bump_t
    width_ratio = sqrt(Q-M*M)/M
    close(width_ratio,1,2.e-13)
    score = M*sqrt(K)
    assert score>B
    for D in (0.5,1.,7.):
        # The dilation with scale M/D fixes both the mean and the width.
        scale = M/D
        close(M/scale, D)
        close(sqrt(Q-M*M)/scale, D)
        close(D*scale*sqrt(K), score)
    return eps,width_ratio,score

print("R, bump weight, sigma_x/D, D*sigma_p/hbar, twice this value:")
last = float('inf')
for radius in (100.,300.,1000.,3000.):
    eps,width_ratio,score = constrained(radius)
    assert score < last
    last = score
    print(f"{radius:4.0f} {eps:.10e} {width_ratio:.14f} {score:.10f} {2*score:.10f}")
close(eps*radius**2, 2*mean*mean-second,0.003)
close(radius*(score-B),B*(2*mean*mean-second)/mean,0.005)
print("All numerical checks passed.")
