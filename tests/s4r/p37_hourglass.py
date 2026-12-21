"""Independent S4R virtual-work check, with stiffness frozen during variation."""
import numpy as np


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def frame(x):
    t = deriv @ x
    n = unit(np.cross(*t))
    a = unit(t[0])
    base = np.stack([a, np.cross(n, a), n])
    return base, np.linalg.solve(t @ base[:2].T, deriv)


def energy(x, d):
    base, _ = frame(x)
    q = mode @ x @ base.T - pos0
    r = mode @ d @ base.T - dir0
    return .5 * (q[:2] @ q[:2] + kb * (r @ r))


def loads(x, d):
    base, grad = frame(x)
    q = mode @ x @ base.T - pos0
    f = q[:2] @ base[:2]
    r = kb * (mode @ d - dir0 @ base)
    moment = np.cross(d, np.outer(mode, r))
    torque = np.cross(mode @ x, f) + np.cross(mode @ d, r)
    t = base @ torque
    spin = np.outer(t[0]*grad[1] - t[1]*grad[0], base[2])
    spin += np.outer(t[2]*grad[0], base[1])
    return np.outer(mode, f) - spin, moment, torque


def check_bend():
    # Exact 2x2 integration for the pure butterfly shear mode on affine maps.
    pts = np.array([[-1,-1],[-1,1],[1,-1],[1,1]]) / np.sqrt(3.)
    for jac in (np.eye(2),np.array([[2.,.7],[0.,.8]])):
        shear = .5*pts[:,::-1] @ np.linalg.inv(jac)
        expected = np.mean(np.sum(shear**2,axis=1))
        actual = np.sum(jac**2)/(12.*np.linalg.det(jac)**2)
        np.testing.assert_allclose(actual,expected,rtol=1e-13)


if __name__ == '__main__':
    check_bend()
    deriv = .25*np.array([[-1, 1, 1, -1], [-1, -1, 1, 1]])
    rng = np.random.default_rng(37)
    kb = .08
    peak = np.zeros(3)
    for _ in range(1000):
        ref = np.column_stack([4*deriv.T, np.zeros(4)]) + rng.normal(size=(4,3))*.2
        basis, g = frame(ref)
        h = np.array([1., -1., 1., -1.])
        mode = h - (h @ ref @ basis[:2].T) @ g
        pos0 = mode @ ref @ basis.T
        dir0 = mode @ unit(basis[2]+rng.normal(size=(4,3))*.2) @ basis.T
        x = ref + rng.normal(size=(4,3))*.4
        d = unit(rng.normal(size=(4,3)))
        v, w = rng.normal(size=(2,4,3))
        f, m, old = loads(x,d)
        assert np.linalg.norm(f.sum(axis=0)) < 1e-12
        net = (np.cross(x,f)+m).sum(axis=0)
        eps = 1e-6
        dx, dd = eps*v, eps*np.cross(w,d)
        fd = (energy(x+dx,unit(d+dd))-energy(x-dx,unit(d-dd)))/(2*eps)
        err = abs(fd-(f*v+m*w).sum())/max(1.,abs(fd))
        peak = np.maximum(peak,[np.linalg.norm(old),np.linalg.norm(net),err])
    print('old torque, corrected torque, work error:',peak)
    assert peak[0] > 1 and peak[1] < 1e-11 and peak[2] < 1e-7
