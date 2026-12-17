"""Check the director variation against finite differences for arbitrary virtual rotations."""
import numpy as np

rng = np.random.default_rng(37)


def project(v):
    return v / np.linalg.norm(v,axis=-1,keepdims=True)


def work(d,f):
    avg = d.mean(axis=0)
    n = project(avg)
    field = (d - np.outer(d@n,n))/np.linalg.norm(avg)
    return (field*f).sum()


def moments(d,f):
    avg = d.mean(axis=0)
    n = project(avg)
    inv = 1/np.linalg.norm(avg)
    pd = inv*(d-np.outer(d@n,n))
    pf = inv*(f-np.outer(f@n,n))
    corr = -.25*inv*((d@n)@pf+(f@n)@pd+(f*pd).sum()*n)
    return np.cross(d,pf+corr)


err = []
for i in range(1000):
    dirs = project(rng.standard_normal((4,3)))
    if np.linalg.norm(dirs.mean(axis=0)) < .1:
        continue
    force = rng.standard_normal((4,3))
    force -= force.mean(axis=0)
    omega = rng.standard_normal((4,3))
    step = np.cross(omega,dirs)*1.e-6
    diff = (work(project(dirs+step),force)-work(project(dirs-step),force))/2.e-6
    exact = (omega*moments(dirs,force)).sum()
    err.append(abs(diff-exact)/max(1,abs(exact)))
print(len(err),max(err))
assert max(err)<1.e-7
