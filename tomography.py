"""Calibrated qutrit tomography with four mutually unbiased bases."""
import csv
import numpy as np


def design():
    j = np.arange(3)
    bases = [np.eye(3)]
    for a in range(3):
        phase = (a*j[:, None]**2 + np.outer(j,j)) % 3
        bases.append(np.exp(2j*np.pi*phase/3)/np.sqrt(3))
    b = np.array(bases)
    return np.einsum('bik,bjk->bkij', b, b.conj())


P = design()


def channel(error):
    if not 0 <= error < 2/3:
        raise ValueError('Readout error must be in [0, 2/3)')
    return (1-1.5*error)*np.eye(3) + error/2


def probabilities(rho, error=0):
    p = np.einsum('bkij,ji->bk', P, rho).real @ channel(error)
    if p.min() < -1e-10 or not np.allclose(p.sum(axis=1),1):
        raise ValueError('Invalid probabilities')
    return np.maximum(p,0)


def inverse(counts, error=0):
    counts = np.asarray(counts, float)
    if (counts.shape != (4,3) or not np.isfinite(counts).all()
            or counts.min() < 0 or counts.sum(axis=1).min() <= 0):
        raise ValueError('Expected four nonempty rows of three nonnegative counts')
    q = counts/counts.sum(axis=1, keepdims=True)
    p = np.linalg.solve(channel(error), q.T).T
    return np.einsum('bk,bkij->ij',p,P) - np.eye(3)


def physical(a):
    """Frobenius projection by Euclidean projection of eigenvalues onto the simplex."""
    w, v = np.linalg.eigh((a+a.conj().T)/2)
    s = w[::-1]
    shift = (s.cumsum()-1)/np.arange(1,len(s)+1)
    theta = shift[s>shift][-1]
    return (v*np.maximum(w-theta,0)) @ v.conj().T


def distance(a,b):
    return float(np.abs(np.linalg.eigvalsh(a-b)).sum()/2)


def target():
    psi = np.array([1,1j,-.5])/1.5
    return .97*np.outer(psi,psi.conj()) + .01*np.eye(3)


def benchmark(seed=42, repeats=200):
    rng = np.random.default_rng(seed)
    truth = target()
    probs = probabilities(truth,.08)
    for shots in [50,200,1000,5000]:
        errors = []
        for _ in range(repeats):
            n = np.array([rng.multinomial(shots,p) for p in probs])
            a, b = inverse(n), inverse(n,.08)
            errors.append([distance(physical(a), truth),distance(physical(b),truth),
                           np.linalg.eigvalsh(b).min() < -1e-10])
        x = np.array(errors)
        delta = x[:,0] - x[:,1]
        yield (shots, *x.mean(axis=0), delta.mean(), delta.std(ddof=1)/np.sqrt(repeats))


if __name__ == '__main__':
    with open('results.csv','w',newline='') as f:
        out = csv.writer(f)
        out.writerow('shots_per_basis naive_distance calibrated_distance nonphysical_fraction paired_gain gain_se'.split())
        for row in benchmark():
            print(np.round(row,6))
            out.writerow(row)
