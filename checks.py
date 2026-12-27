"""Numerical illustrations for Universal Gaussian replacement and quantum Brascamp-Lieb inequalities."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import itertools
import math
import numpy as np

def ccr(d):
    eye=np.eye(d)
    # Order the positions together, followed by the momenta.
    j=np.block([[0*eye,eye],[-eye,0*eye]])
    u=np.block([[eye,1j*eye],[eye,-1j*eye]])/np.sqrt(2)
    return j,u

def thermal(n):
    return np.diag(np.tile(n+.5,2))

def defect(n,xi,mu,chi,grad):
    j,u=ccr(len(n))
    x=j@xi
    # Recover the expectation and the commutator from the Weyl function.
    left=u.conj()@(-1j*grad-chi*(mu+.5*x))
    comm=u.conj()@(-x*chi)
    return left+np.r_[n,-1-n]*comm

def network_checks():
    rng=np.random.default_rng(318405)
    worst=0.
    for _ in range(150):
        e=int(rng.integers(1,4))
        xi=rng.normal(size=2*e)*.5
        nout=rng.uniform(1.,3.,e)
        j,u=ccr(e)
        y=thermal(nout)
        total_j=j.copy()
        ports=[]
        for d in (1,2,3):
            # Each input is a displaced thermal mixture. No phase symmetry is imposed.
            ji,ui=ccr(d)
            n=rng.uniform(.3,1.,d)
            gain=rng.normal(size=(2*e,2*d))*.062
            y-=gain@thermal(n)@gain.T
            total_j-=gain@ji@gain.T
            local=gain.T@xi
            means=rng.normal(size=(5,2*d))
            probs=rng.dirichlet(np.ones(5))
            cov=thermal(rng.uniform(.1,1.5,d))
            weighted=probs*np.exp(1j*(means@local)-.5*local@cov@local)
            chi=weighted.sum()
            grad=1j*(weighted@means)-cov@local*chi
            avg=probs@means
            q=defect(n,local,avg,chi,grad)
            ports.append((gain,u@gain@ui.conj().T,chi,grad,avg,q))
        assert np.min(np.linalg.eigvalsh(y+.5j*total_j))>0
        noise=np.exp(-.5*xi@y@xi)
        chi0=noise*np.prod([v[2] for v in ports])
        grad0=-y@xi*chi0
        mu0=np.zeros(2*e)
        rhs=np.zeros(2*e,complex)
        for i,(gain,c,chi,grad,avg,q) in enumerate(ports):
            rest=noise*np.prod([v[2] for k,v in enumerate(ports) if k!=i])
            grad0+=rest*gain@grad
            mu0+=gain@avg
            rhs+=rest*c.conj()@q
        exact=defect(nout,xi,mu0,chi0,grad0)
        worst=max(worst,np.max(abs(exact-rhs)))
    assert worst<2e-13
    print('150 three-input Weyl transport identities, maximum error below 2e-13')

def ell(a,b):
    if a==b:return a
    return (a-b)/(math.log(a)-math.log(b))

def weights():
    f=lambda x:x/math.sinh(x) if x else 1.
    count=0
    for n,a,b,sign in itertools.product((.001,.1,1.,10.,100.),(.0001,.2,.75),(.0001,.2,.75),(-1,1)):
        x=.5*math.log(a/b); h=math.log1p(1/n)
        p,q=(n,n+1) if sign==1 else (n+1,n)
        y=-.5*h*sign
        value=ell(a,b)*f(x)*f(y)/(h*f(x+y))
        assert math.isclose(value,ell(p*a,q*b),rel_tol=1e-11)
        count+=1
    print(f'{count} interpolated logarithmic mean identities')

def integer_ranks():
    # Enumerate integral minors and evaluate the maximum exponent independently of the greedy formula.
    rng=np.random.default_rng(2512)
    tests=0
    for _ in range(100):
        r,d=3,6
        k=rng.integers(-2,3,size=(r,d))
        noise=rng.integers(-2,3,size=(r,2))
        mat=np.column_stack((k,noise))
        if np.linalg.matrix_rank(mat)<r:continue
        w=np.r_[rng.integers(-4,5,size=d),0,0]
        def det(j):
            a,b,c=mat[:,j].T
            return int(a@np.cross(b,c))
        highest=max(int(w[list(j)].sum()) for j in itertools.combinations(range(d+2),r) if det(j))
        rank=lambda m:np.linalg.matrix_rank(m) if m.shape[1] else 0
        layered=sum(rank(mat[:,w>=s])+rank(mat[:,w>-s])-r for s in range(1,5))
        assert highest==layered
        tests+=1
    print(f'{tests} maximum determinant exponents against the layer formula')
    for t in [1.,7.,1000.,1e6]:
        v=np.diag([1/t,t,t,t])*.5
        for j,d0 in ((-1,.25),(2,.5),(3,.5)):
            b=np.array([[1.,0.,0.,0.],[0.,1.,0.,0.]])
            if j>=0:b[1,j]=1.
            assert np.isclose(np.linalg.det(b@v@b.T),d0)
    print('12 determinant checks for three canonical one-mode marginals')

def hybrid_offset():
    # Compare the encoded symplectic spectrum to the hybrid conditional entropy.
    rng=np.random.default_rng(981)
    def qentropy(v,j):
        # A Hermitian eigenvalue problem keeps the Williamson computation stable.
        a=np.linalg.cholesky(v)
        eig=np.linalg.eigvalsh(1j*a.T@j@a)
        n=eig[len(j)//2:]-.5
        assert np.all(n>0.)
        return np.sum(np.log1p(n)+n*np.log1p(1/n))
    count=0
    for d,m in itertools.product((1,2,4),(1,2,3)):
        a=rng.normal(size=(d,d))
        x=a@a.T+np.eye(d)
        k=rng.normal(size=(2*m,d))
        c=thermal(rng.uniform(.7,2.,m))
        j0=ccr(m)[0]
        expected=.5*np.linalg.slogdet(2*np.pi*np.e*x)[1]+qentropy(c,j0)
        g=np.block([[x,x@k.T],[k@x,c+k@x@k.T]])
        offset=.5*d*math.log(math.e/(4*math.pi))
        j=np.zeros((2*(m+d),2*(m+d)))
        j[:d,-d:]=np.eye(d)
        j[-d:,:d]=-np.eye(d)
        j[d:-d,d:-d]=j0
        errors=[]
        for t in (100.,1000.,10000.):
            s=np.diag([t]*d+[1.]*(2*m))
            v=np.diag([.5]*d+[0.]*(2*m)+[.5]*d)
            v[:-d,:-d]+=s@g@s
            errors.append(abs(qentropy(v,j)-d*math.log(t)-offset-expected))
        assert errors[-1]<1e-6 and errors[-1]<errors[0]*.001, errors
        count+=1
    print(f'{count} correlated hybrid Gaussian families, offset error below 1e-6 at t=10000')

def thermal_dissipation():
    # Unitary rotations of the first five levels break diagonal symmetry.
    # We work in the eigenbasis of the current state throughout.
    rng=np.random.default_rng(8604)
    count=0
    d=58
    a=np.diag(np.sqrt(np.arange(1,d)),1)
    for z in (.16,.25,.4):
        p=z**np.arange(d)
        p=p/p.sum()
        rho=np.diag(p)
        for _ in range(6):
            u=np.eye(d,dtype=complex)
            u[:5,:5]=np.linalg.qr(rng.normal(size=(5,5))+1j*rng.normal(size=(5,5)))[0]
            b=u.conj().T@a@u
            avg=np.trace(rho@b)
            c=b-avg*np.eye(d)
            energy=np.trace(rho@c.conj().T@c).real
            def dissipator(v):
                g=v.conj().T@v
                return v@rho@v.conj().T-(rho@g+g@rho)/2
            for n in (.1,1.1,4.):
                derivative=(n+1)*dissipator(b)+n*dissipator(b.conj().T)
                observed=-np.diag(derivative)@np.log(p)
                # Q uses the logarithmic mean with the occupations in the indicated order.
                r=n*p[:,None]
                s=(n+1)*p[None,:]
                Q=np.sum((s-r)*(np.log(s)-np.log(r))*abs(c)**2)
                # [a, a*] on the last level is 1-d after truncation.
                correction=math.log1p(1/n)*(energy-n+n*d*p[-1])
                assert abs(observed-Q+correction)<2e-11
                assert n*d*p[-1]<1e-18
                count+=1
    print(f'{count} thermal entropy pairings on 58 levels, maximum error below 2e-11')

def covariance_increment():
    # A mixture of coherent states gives explicit Fourier moments. X is position.
    # Solve for g in the span of four high-frequency cosines and use U=exp(-if(X)).
    shifts=np.array([[-.9,.3],[.6,-1.1],[.4,.9]])
    probs=np.array([.4,.2,.4])
    def chi(k):
        return np.exp(1j*k[...,None]*shifts[:,0]-.25*k[...,None]**2)
    count=0
    for n in (3,5,8,10):
        k=n*np.arange(1,5)
        f=chi(k)
        means=(f@probs).real
        position=((shifts[:,0]+.5j*k[:,None])*f@probs).real
        momentum=(shifts[:,1]*f@probs).real
        constraints=np.vstack([means,position,momentum])
        gram=((chi(k[:,None]+k[None,:])+chi(k[:,None]-k[None,:]))@probs).real/2
        assert np.linalg.eigvalsh(gram).min()>.35
        v=np.linalg.svd(constraints,full_matrices=True)[2][-1]
        for b in (.2,1.,15.):
            h=v*math.sqrt(b/(v@gram@v))
            assert np.max(abs(constraints@h))<1e-12
            assert abs(h@gram@h-b)<1e-12
            assert np.sum(abs(h)/k)<4*math.sqrt(b)/n
            count+=1
    print(f'{count} near-identity covariance increments, maximum moment error below 1e-12')

def memory_checks():
    from decimal import Decimal as D, getcontext
    getcontext().prec=70
    rng=np.random.default_rng(20261227)

    def verify_witness(b):
        C=D(b)
        eps=1/(1+C**3)
        eta=1/(1+C)
        p0=1-1/C
        q0=1-1/C**2
        A=(1-eps)*p0/C
        B=eps*p0
        Ap=(1-eps)*q0/C**2
        Bp=eps*q0
        def quad(a,b):
            return (a.ln()-b.ln())/(a-b)
        exact=eta*quad(Ap,Bp)/quad(A,B)
        assert abs(exact-C/2/(1+C))<D("1e-60")
        # The relative entropy lives on the sole 2x2 block changed by the coherence.
        def divergence(a,b,t2):
            disc=((a-b)**2+4*t2).sqrt()
            x=(a+b+disc)/2
            y=(a+b-disc)/2
            assert y>0
            return x*x.ln()+y*y.ln()-a*a.ln()-b*b.ln()
        t2=A*B/10000
        ratio=divergence(Ap,Bp,t2*eta)/divergence(A,B,t2)
        assert ratio>2*eta
        assert abs(ratio-exact)<D("1e-4")
        # Directly synthesize three product states on the affected memory/system blocks.
        s=(t2/(eps*(1-eps))).sqrt()
        accum=np.zeros((4,4),complex)
        for z in np.exp(2j*np.pi*np.arange(3)/3):
            ket=np.array([float(1-eps)**0.5,z*float(eps)**0.5])
            system=np.array([[float(p0),z.conjugate()*float(s)],[z*float(s),float(p0/C)]])
            assert np.linalg.eigvalsh(system).min()>0
            accum+=np.kron(np.outer(ket,ket.conjugate()),system)/3
        target=np.kron(np.diag([float(1-eps),float(eps)]),np.diag([float(p0),float(p0/C)]))
        target[1,2]=target[2,1]=float(t2.sqrt())
        assert np.max(abs(accum-target))<1e-14
        print(f"b={b:4d} ordinary={float(2*eta):.11f} quadratic={float(exact):.11f} finite={float(ratio):.11f}")
    for b in (5,8,10,100,1000):
        verify_witness(b)

    def generate(d):
        # q...q p...p coordinates
        I=np.eye(d)
        J=np.kron(np.array([[0,1],[-1,0]]),I)
        U=np.block([[I,1j*I],[I,-1j*I]])/2**0.5
        n=rng.uniform(0.15,3,size=d)
        X=rng.normal(size=(d,d)); X=0.12*(X+X.T)
        T=np.diag(np.exp(rng.uniform(-0.55,0.55,size=d)))
        S=np.block([[T,np.zeros_like(T)],[X@T,np.linalg.inv(T)]])
        assert np.linalg.norm(S@J@S.T-J)<1e-12
        V=S@np.diag(np.tile(n+0.5,2))@S.T
        P=V-0.5j*J
        beta=np.linalg.inv(S).T@np.diag(np.tile(np.log1p(1/n),2))@np.linalg.inv(S)
        D0=np.diag(np.r_[n,n+1])
        F=U@np.linalg.inv(S)
        assert np.linalg.norm(F@P@F.conj().T-D0)<1e-11
        return P,V,J,beta
    def maxratio(A,B):
        L=np.linalg.cholesky(B)
        return np.linalg.eigvalsh(np.linalg.solve(L,A)@np.linalg.inv(L.conj().T)).max()
    mx=0.0
    for count in range(100):
        d=int(rng.integers(1,4))
        P,V,J,beta=generate(d)
        Q=np.zeros_like(P)
        R=np.zeros_like(beta)
        extra=[]
        for e in (1,2,3):
            W,Y,Jp,betap=generate(e)
            K=rng.normal(size=(2*e,2*d))*.12
            # Make the channel CP by reducing its gain.
            K/=max(1,(1.1*maxratio(K@P@K.T,W))**.5)
            assert np.linalg.eigvalsh(W-K@P@K.T).min()>-1e-10
            weight=rng.uniform(.1,2.)
            Q+=weight*K.T@np.linalg.inv(W)@K
            R+=weight*K.T@betap@K
            extra.append((Y,Jp,K,weight))
        lam=maxratio(Q,np.linalg.inv(P))
        assert maxratio(R,beta)<=lam+1e-10
        for u in np.linspace(-1,1,21):
            U=sum(weight*K.T@np.linalg.inv(Y-0.5j*u*Jp)@K for Y,Jp,K,weight in extra)
            assert maxratio(U,np.linalg.inv(V-.5j*u*J))<=lam+1e-10
        t,w=np.polynomial.legendre.leggauss(64)
        B=sum(.5*b*np.linalg.inv(V-.5j*a*J) for a,b in zip(t,w))
        mx=max(mx,np.max(np.abs(B-beta)))
    assert mx<1e-10
    print(f"100 independent networks, 2100 resolvent tests, max Gibbs error {mx:.3g}")
    # Compare a Schur expansion with both the symplectic entropy and resolvent formula.
    def entropy(V,J):
        spectrum=np.sort(np.real(np.linalg.eigvals(1j*J@V)))
        n=spectrum[len(spectrum)//2:]-.5
        assert np.min(n)>0
        return np.sum((n+1)*np.log1p(n)-n*np.log(n))
    P,V,J,beta=generate(2)
    Z=rng.normal(size=(4,2))*.14
    v=Z@np.array([1,-1j])/2**.5
    J0=np.array([[0.,1.],[-1.,0.]])
    Jall=np.block([[J,np.zeros((4,2))],[np.zeros((2,4)),J0]])
    def profile(s):
        x=np.linalg.solve(V-.5j*(1-2*s)*J,v)
        return np.vdot(v,x).real
    t,w=np.polynomial.legendre.leggauss(64)
    for m in (.5,.1,.01,1e-10,1e-30):
        # Split off the exact singularity before integration.
        expected=profile(0)*np.log1p(1/m)+sum(.5*b*(profile((a+1)/2)-profile(0))/(m+(a+1)/2) for a,b in zip(t,w))
        print(f"m={m:g} normalized resolvent coefficient={expected/np.log1p(1/m):.9f}, limiting quadratic form={profile(0):.9f}")
        if m>=.01:
            W=(m+.5)*np.eye(2)
            def f(z):
                A=np.block([[V,z*Z],[z*Z.T,W]])
                return (entropy(V,J)+entropy(W,J0)-entropy(A,Jall))/z**2
            observed=(4*f(.0005)-f(.001))/3
            assert abs(observed-expected)<3e-7, (m,observed,expected)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    network_checks()
    weights()
    thermal_dissipation()
    integer_ranks()
    covariance_increment()
    hybrid_offset()
    memory_checks()
    print('All checks passed.')
