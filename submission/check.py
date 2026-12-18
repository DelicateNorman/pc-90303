"""PC-90303 finite diagnostics. Independent small state-vector calculations."""
from itertools import product
from math import log2, sqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

H = np.array([[1, 1], [1, -1]])/sqrt(2)
I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
rng = np.random.default_rng(303)


def close(u, v, tol=3e-11):
    np.testing.assert_allclose(u, v, atol=tol, rtol=tol)


def vn(rho):
    x = np.linalg.eigvalsh(rho)
    assert x.min() > -1e-11
    x = x[x > 1e-14]
    return -np.dot(x, np.log2(x))


def joint_entropy(psi, keep):
    # Last index purifies the physical state. Dephase the retained
    # physical registers, trace the rest, and sum the entropies of
    # the subnormalized reference blocks.
    e = psi.shape[-1]
    cols = np.moveaxis(psi, keep, range(len(keep))).reshape(2**len(keep), -1, e)
    return sum(vn(x.conj().T @ x) for x in cols)


def potential(psi, owners, q):
    marginals = [joint_entropy(psi, [j for j, k in enumerate(owners) if k == i])
                 for i in range(q)]
    return sum(marginals) - joint_entropy(psi, list(range(len(owners)))) - (
        q-1)*joint_entropy(psi, [])


def parity(x):
    return x.bit_count() % 2


def wave(rows, d, weights):
    # Character index is kept as a coherent reference.
    psi = np.zeros((2,)*len(rows)+(2**d,))
    for x in range(2**d):
        out = tuple(parity(x & u) for u in rows)
        psi[out] += np.sqrt(weights/2**d)*[(-1)**parity(x & z) for z in range(2**d)]
    close(np.linalg.norm(psi), 1)
    return psi


def check_updates():
    # Minimal sets with private and repeated coordinates, random
    # redundant linear rows, and both dense and singular priors.
    n = fair = split = strict = 0
    for q, d, run in product([2, 3, 4], [2, 3], range(6)):
        rows = [1 << i for i in range(d)]+list(map(int, rng.integers(0, 2**d, run % 4)))
        owners = rng.integers(0, q, len(rows)).tolist()
        p = rng.uniform(0.01, 1, 2**d)
        if run % 2:
            p[::3] = 0
        p /= sum(p)
        psi = wave(rows, d, p)
        before = potential(psi, owners, q)

        for j in range(len(rows)):
            for basis in [I, H]:
                after = mass = 0
                local = []
                for v in basis:
                    y = np.tensordot(v, psi, axes=(0, j))
                    g = np.linalg.norm(y)**2
                    if g < 1e-14:
                        continue
                    a = potential(y/sqrt(g), owners[:j]+owners[j+1:], q)
                    mass += g
                    after += a*g
                    local.append((g, a))
                close(mass, 1)
                assert before+1e-10 >= after
                n += 1
                strict += int(before > after+1e-7)
                if len(local) == 2:
                    if abs(local[0][0]-0.5) < 1e-9:
                        # Our continuously generated priors avoid accidental
                        # unbiased syndrome splits, up to numerical tolerance.
                        close(local[0][1], local[1][1])
                        fair += 1
                    else:
                        split += 1
    assert strict and split and fair
    print("Reference entropy tests:", n, "updates;", fair, "balanced;", split,
          "biased splits;", strict, "strict drops")
    # A local Hadamard on a rotated Bell state can increase dephased J.
    rot = (H/sqrt(2))[:, :, None]
    close(potential(rot, [0, 1], 2), 0)
    close(potential(np.tensordot(H, rot, 1), [0, 1], 2), 1)
    print("Basis-change control: potential 0 -> 1")


def apply(psi, gate, j):
    return np.moveaxis(np.tensordot(gate, psi, axes=(1, j)), 0, j)


def cnot(psi, j, k):
    y = np.moveaxis(psi, (j, k), (0, 1)).copy()
    y[1] = y[1, ::-1].copy()
    return np.moveaxis(y, (0, 1), (j, k))


def triangle(z):
    # Pairs AB, BC, CA; wire order A0 A1 B0 B1 C0 C1.
    y = np.zeros((2,)*6)
    for i, j, k in product(range(2), repeat=3):
        y[i,k,i,j,j,k] = (-1)**(z[0]*i+z[1]*j+z[2]*k)/sqrt(8)
    return y


def circuit(z, test, extra=I):
    y = triangle(z)
    for j in (0, 2, 4):
        y = cnot(y, j, j+1)
    total = overlap = 0.
    syndrome = np.zeros(2)
    for a, b, c in product(range(2), repeat=3):
        if test == 'Z':
            w = y[:, a, :, b, :, c]
            # Retained bits are (i,i,j); b=i XOR j.
            w = apply(w, X if b else I, 2)
        else:
            w = np.einsum('abcdef,a,c,e->bdf', y, H[a], H[b], H[c])
            # A nonlocal X parity selects subsequent local gates.
            if a ^ b ^ c:
                w = apply(apply(w, X, 0), extra, 1)
            if b:
                w = apply(w, Z, 2)
        g = np.linalg.norm(w)**2
        syndrome[a ^ b ^ c] += g
        total += g
        overlap += abs(w[0,0,0]+w[1,1,1])**2/2
    close(total, 1)
    if test == 'Z':
        close(syndrome[0], 1)
        close(overlap, 1-sum(z) % 2)
    else:
        close(syndrome[sum(z) % 2], 1)
    return overlap


def networks():
    labels = list(product(range(2), repeat=3))
    fs = np.array([[circuit(z, 'Z')] + [circuit(z, 'X', u) for u in [I, X, Z, H]]
                   for z in labels])
    assert np.all(fs[:, 4] <= fs[:, 2]+fs[:, 3]+1e-12)
    # q=2: sum over the two crossing phases for each internal label.
    for j, a in product(range(3), range(2)):
        assert np.all(fs[[z[j] == a for z in labels], :4].sum(axis=0) <= 2+1e-12)
    for rates in product([0., 0.1, 0.31, 0.5], repeat=3):
        w = np.prod(np.where(np.array(labels), rates, 1-np.array(rates)), axis=1)
        assert np.all(np.sqrt(w) @ fs[:, :4] <= sqrt(2)+1e-12)
        close(w @ fs[:, 0], (1+np.prod(1-2*np.array(rates)))/2)
    print("8 input labels, Z fusion and 4 adaptive variants; 64 product laws and 3 cuts")


def fusion(z1, z2):
    # Independent explicit star: endpoint register, two center wires, endpoint.
    phi = [np.diag([1., (-1.)**z])/sqrt(2) for z in [z1, z2]]
    raw = np.einsum('ab,cd->abcd', *phi)
    w = cnot(raw, 1, 2)
    f = 0
    for y in [0, 1]:
        out = apply(w[:, :, y, :], X if y else I, 2)
        close(np.linalg.norm(out)**2, 0.5)
        f += abs(out[0,0,0]+out[1,1,1])**2/2
    close(f, float(z1 == z2))
    return f


def high_rate():
    overlaps = {z: fusion(*z) for z in product(range(2), repeat=2)}
    labels = list(product(range(2), repeat=6))
    # Two pairs per edge: AB0 AB1 BC0 BC1 CA0 CA1.
    f = np.array([overlaps[a, e]*overlaps[b, c]*overlaps[d, h]
                  for a, b, c, d, e, h in labels])
    close(sum(f), 8)
    bad = np.sqrt(f/sum(f)) @ f
    close(bad, sqrt(8))
    assert bad > 1  # not a product across edges
    print("Nonproduct control: %.8f would exceed 1" % bad)
    for p in [0, 0.05, 0.1, 0.28, 0.5, 0.8, 1]:
        w = np.prod(np.where(labels, p, 1-p), axis=1)
        close(np.sqrt(w) @ f, 1)
        for m in [3, 4, 7]:
            observed = (w @ f)*2.**(3-m)
            close(observed, 2.**(3-m)*((1-p)**2+p**2)**3)
    print("64 two-triangle phase strings; 21 high-rate equalities, including endpoints")


if __name__ == "__main__":
    check_updates()
    networks()
    high_rate()
