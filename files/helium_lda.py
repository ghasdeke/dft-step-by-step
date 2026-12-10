# A complete Kohn-Sham calculation: helium atom, LDA (Slater exchange + VWN correlation), 6-31G basis.
# This is the program shown on the page "The whole calculation on one page".
import numpy as np
from scipy.special import erf
from scipy.linalg import eigh

# ---- basis: two contracted s-type Gaussians (6-31G for helium)
shells = [([38.421634, 5.778030, 1.241774], [0.023766, 0.154679, 0.469630]),
          ([0.297964], [1.0])]
prim = [(a, c*(2*a/np.pi)**0.75, m) for m, (al, co) in enumerate(shells) for a, c in zip(al, co)]
n, Z = len(shells), 2.0

# ---- integrals over s-type Gaussians on one centre (closed formulas)
S = np.zeros((n, n)); T = np.zeros((n, n)); V = np.zeros((n, n)); eri = np.zeros((n, n, n, n))
for a, ca, i in prim:
    for b, cb, j in prim:
        p = a + b
        S[i, j] += ca*cb*(np.pi/p)**1.5
        T[i, j] += ca*cb*3*a*b/p*(np.pi/p)**1.5
        V[i, j] += -Z*ca*cb*2*np.pi/p
        for c, cc, k in prim:
            for d, cd, l in prim:
                q = c + d
                eri[i, j, k, l] += ca*cb*cc*cd*2*np.pi**2.5/(p*q*np.sqrt(p + q))
norm = 1/np.sqrt(np.diag(S))                      # normalize the contracted functions
S, T, V = [M*np.outer(norm, norm) for M in (S, T, V)]
eri *= np.einsum('i,j,k,l->ijkl', norm, norm, norm, norm)

# ---- radial grid (Becke's mapping of Gauss-Chebyshev points) and the basis functions on it
ng = 60
x = np.cos(np.arange(1, ng + 1)*np.pi/(ng + 1))
r = (1 + x)/(1 - x)
w = np.pi/(ng + 1)*np.sqrt(1 - x**2)*2/(1 - x)**2*4*np.pi*r**2
chi = np.zeros((n, ng))
for a, c, m in prim:
    chi[m] += norm[m]*c*np.exp(-a*r**2)

# ---- the functional: energy per volume e(rho) and its derivative v = de/drho
def lda(rho):
    ex = -0.75*(3/np.pi)**(1/3)*rho**(4/3)
    vx = -(3/np.pi)**(1/3)*rho**(1/3)
    A, x0, b, c = 0.0310907, -0.10498, 3.72744, 12.9352          # VWN (1980), fit to Ceperley and Alder
    xx = np.sqrt((3/(4*np.pi*rho))**(1/3)); X = xx*xx + b*xx + c; X0 = x0*x0 + b*x0 + c
    Q = np.sqrt(4*c - b*b); at = np.arctan(Q/(2*xx + b))
    ec = A*(np.log(xx*xx/X) + 2*b/Q*at - b*x0/X0*(np.log((xx - x0)**2/X) + 2*(b + 2*x0)/Q*at))
    dec = A*(2/xx - (2*xx + b)/X - 4*b/(Q*Q + (2*xx + b)**2)
             - b*x0/X0*(2/(xx - x0) - (2*xx + b)/X - 4*(b + 2*x0)/(Q*Q + (2*xx + b)**2)))
    return ex + rho*ec, vx + ec - xx/6*dec

# ---- self-consistent field
P = np.zeros((n, n)); E_old = 1.0                             # no electrons yet: the first matrix is T + V
for it in range(1, 50):
    rho = np.einsum('ij,ig,jg->g', P, chi, chi)                  # density on the grid
    e, v = lda(np.maximum(rho, 1e-300))
    Exc = np.sum(w*e)                                            # exchange-correlation energy
    Vxc = np.einsum('g,ig,jg->ij', w*v, chi, chi)                # exchange-correlation matrix
    J = np.einsum('ijkl,kl->ij', eri, P)                         # Coulomb matrix
    E = np.sum(P*(T + V)) + 0.5*np.sum(P*J) + Exc                # energy of the density just used
    print(f'{it:3d}  E = {E:.8f}  Exc = {Exc:.8f}')
    if abs(E - E_old) < 1e-9: break
    E_old = E
    F = T + V + J + Vxc                                          # Kohn-Sham matrix
    eps, C = eigh(F, S)                                          # F C = S C eps
    P = 2*np.outer(C[:, 0], C[:, 0])                             # one doubly occupied orbital

print('orbital energies', eps)
print('electrons on the grid', np.sum(w*rho))
print('T', np.sum(P*T), 'V', np.sum(P*V), 'J', 0.5*np.sum(P*J), 'Exc', Exc)

# ---- for comparison: Hartree-Fock with the same integrals (exchange matrix K instead of Vxc)
P = np.zeros((n, n))
for it in range(50):
    J = np.einsum('ijkl,kl->ij', eri, P); K = np.einsum('ikjl,kl->ij', eri, P)
    F = T + V + J - 0.5*K
    eps, C = eigh(F, S); Pn = 2*np.outer(C[:, 0], C[:, 0])
    if np.abs(Pn - P).max() < 1e-10: break
    P = Pn
J = np.einsum('ijkl,kl->ij', eri, P); K = np.einsum('ikjl,kl->ij', eri, P)
print('Hartree-Fock energy', np.sum(P*(T + V)) + 0.5*np.sum(P*J) - 0.25*np.sum(P*K), ' orbital energies', eps)
