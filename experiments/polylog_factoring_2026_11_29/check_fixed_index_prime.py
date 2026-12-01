"""Dense prime and Fourier controls for the fixed-index prime-padding reduction."""
from math import gcd, prod
import numpy as np
from sympy import primerange

from fixed_index_prime import fixed_index_flag, public_estimate
from riemann_group import unity_classes


def cohort(components, distortions):
    n = prod(components)
    roots = unity_classes(components)
    R = len(roots)
    order = 4*R
    primes = np.array(list(primerange(n,2*n)),dtype=np.int64)
    a = np.array([pow(int(p),-1,n) for p in primes],dtype=np.int64)
    hidden = [r for r in roots if r not in (1,n-1)]
    phases = np.array([((r-1)*a % n)/n for r in roots])
    coord = phases+1/(n*primes)
    mass = 2*np.sum(np.cos(np.pi*coord)**-2,axis=0)
    gate = 8*np.minimum(2*a % n,(-2*a) % n) <= n
    witness = np.zeros(len(primes))
    for r in hidden:
        x = ((r-1)*a % n)/n-.5
        witness += (np.sinc(order*x)/np.sinc(x))**2 - 1/order
    # A direct CRT control using all roots on each small sample of padded moduli.
    for i in range(0,len(primes),max(1,len(primes)//20)):
        ell = int(primes[i])
        M = n*ell
        direct = sum(np.sin(np.pi*(abs(M-2*h)/(2*M)))**-2
                     for h in unity_classes([*components,ell]))
        assert np.isclose(direct,mass[i],rtol=1e-8)
    frequencies = {j*(r-1) % n for r in hidden for j in range(1,order)}
    frequencies = sorted(f for f in frequencies if 1 < gcd(f,n) < n)
    for D in distortions:
        threshold = 16*D*R*order**2
        # Use the least admissible answer on the entire prime cohort.
        flags = gate & (mass/D > threshold)
        assert np.count_nonzero(flags) and np.min(witness[flags]) > .25
        # The largest admissible reading maximizes the support.
        broad = gate & (mass*D > threshold)
        assert np.min(witness[broad]) > .25
        signal = np.zeros(n)
        signal[a[flags]] = 1
        fourier = abs(np.fft.rfft(signal))/n
        best = max(fourier[min(f,n-f)] for f in frequencies)
        assert best >= np.count_nonzero(flags)/(4*n*R)
        public = np.array([float(public_estimate(n,int(p),D)) for p in primes])
        assert np.all(public <= D*mass*(1+1e-10))
        # Directly exercise the chosen-input gate on every accepted query,
        # plus evenly spaced negatives. Excluded moduli must produce zero.
        for i in set(np.flatnonzero(flags)) | set(range(0,len(primes),max(1,len(primes)//70))):
            def read(M):
                assert M == n*int(primes[i])
                return mass[i]/D
            assert fixed_index_flag(n,int(a[i]),R,D,read) == int(flags[i])
        failure = np.mean(public*D < mass)
        print(components,"D",D,"primes",len(primes),"accepted",int(sum(flags)),
              "best harmonic",round(float(best),7),"public failure",round(float(failure),5))


if __name__ == "__main__":
    cohort([701,709],(1,2,4))
    cohort([43,53,59],(1,2))
    cohort([61**2,71],(1,2))
