"""Internal cosmic clock and a conditional topology test. Python 3 + SciPy.
Data and provenance in TEST_SPEC.md. No external files or random draws.
"""
from math import acos, asinh, degrees, sqrt, isclose, cosh
from itertools import product
import json

from scipy.integrate import quad
from scipy.optimize import brentq

# Rounded background parameters. DESI DR2 II Table IV already reports the
# ratio and error. Avoid dividing two rounded correlated means.
CENTRE = (67.4, 0.315, 3402., 1089.92)
DESI = [
    ("LRG1", .510, .622, .017), ("LRG2", .706, .892, .021),
    ("LRG3+ELG1", .934, 1.223, .019), ("ELG2", 1.321, 1.948, .045),
    ("QSO", 1.484, 2.386, .136), ("Lya", 2.330, 4.518, .097),
]
LIMITS = (.97,.985)
MPC_KM = 3.0856775814913673e19
SEC_GYR = 1e9*365.25*86400
errors = {}


def check(name, a, b):
    delta = abs(a-b) / max(1.,abs(a),abs(b))
    errors[name] = max(delta,errors.get(name,0.))
    if not isclose(a,b,rel_tol=1.e-8,abs_tol=1.e-8):
        raise ArithmeticError((name,a,b))


def integral(f, a, b):
    return quad(f, a, b, epsabs=2e-13, epsrel=2e-13, limit=300)[0]


def rescale(shares, factor, power):
    terms = [w*factor**p for w,p in zip(shares,(0,1,power))]
    return [t/sum(terms) for t in terms]


class Model:
    # x = matter/radiation and a=1 today. Power p supplies an equation of state.
    def __init__(self, params, power=4):
        self.params = params
        h0,self.m,eq,star = params
        self.x0 = 1+eq
        self.xstar = self.x0/(1+star)
        self.r = self.m/self.x0
        self.v = 1-self.r-self.m
        self.p = power
        self.K = self.v/self.r/self.x0**power
        self.hubble_time = MPC_KM/h0/SEC_GYR
        # c in billion light-years per billion Julian years is 1.
        self.unit = sqrt(self.r)/self.m

    def F(self,x):
        return 1+x+self.K*x**self.p

    def fractions(self,x):
        return [w/self.F(x) for w in (1.,x,self.K*x**self.p)]

    def rate(self,x):
        return sqrt(self.r*self.F(x))*(self.x0/x)**2

    def travel(self,x1,x2):
        # H0 times comoving distance divided by c
        return self.unit*integral(lambda x: 1/sqrt(self.F(x)),x1,x2)

    def age(self,x):
        return self.unit/self.x0*integral(lambda u: u/sqrt(self.F(u)),0,x)

    def E(self,z):
        a = 1/(1+z)
        return sqrt(self.r+self.m*a+self.v*a**self.p)/a**2

    def direct(self,a,b,moment=0):
        return integral(lambda t: t**moment/sqrt(self.r+self.m*t+self.v*t**self.p),a,b)

    def checks(self):
        for x in (.01,1.,self.xstar,10.,self.x0/3,self.x0,self.x0*3):
            s = self.fractions(x)
            r,m,v = s
            check("normalization",sum(s),1.)
            check("K relative",v*r**(self.p-1)/m**self.p/self.K,1.)
            check("rate",self.rate(x),self.E(self.x0/x-1))
            check("travel",self.travel(0,x),self.direct(0,x/self.x0))
            check("age",self.age(x),self.direct(0,x/self.x0,1))
            for b,c in ((1.7,3.1),(1.7,1/1.7),(.03,.4)):
                u = rescale(rescale(s,b,self.p),c,self.p)
                for i in range(3):
                    check("composition",u[i],self.fractions(b*c*x)[i])
                    if b*c == 1.:
                        check("inverse",u[i],s[i])
            if self.p==4:
                # dtheta/d(H0*t) = sqrt(v_today)*(3+f_light)
                theta = 2*asinh(sqrt(v/(m+r)))
                h = lambda u: (3+1/(1+u))*u/sqrt(self.F(u))
                check("clock integral",theta,
                      sqrt(self.v)*self.unit/self.x0*integral(h,0,x))
                check("hyperbola",cosh(theta),1+2*v/(r+m))
        for s in ([1.,0.,0.],[0.,1.,0.],[0.,0.,1.]):
            assert rescale(s,2.,self.p)==s

    def data(self):
        rows = []
        for name,z,value,sigma in DESI:
            x = self.x0/(1+z)
            y = self.rate(x)*self.travel(x,self.x0)
            check("AP",y,self.E(z)*integral(lambda u: 1/self.E(u),0,z))
            rows.append(dict(sample=name,z=z,reported=value,error=sigma,
                             model=y,standardized=(y-value)/sigma))
        return dict(power=self.p,points=rows,
                    diagonal_sum_sq=sum(a['standardized']**2 for a in rows))

    def topology(self):
        assert self.p == 4
        x0,xs = self.x0,self.xstar
        xa = brentq(lambda x: 2*self.K*x**4-x-2,1.,x0)
        a0 = xa/x0
        direct = brentq(lambda a: 2*self.v*a**4-self.m*a-2*self.r,0,1.)
        check("transition",a0,direct)
        t0 = self.age(x0)
        tau = self.hubble_time
        light = self.travel(0,xa)
        last = self.travel(xs,x0)
        now = self.travel(0,x0)
        # Transform the future tail with u=1/a for a second quadrature.
        whole = now+integral(lambda u:1/sqrt(self.r*u**4+self.m*u**3+self.v),0,1)
        check("infinite travel",whole,self.direct(0,float("inf")))
        # Pure dust and pure radiation have exact cosh forms with exponents n.
        for n in (3,4):
            for a in (.02,.6,1.):
                rho0 = 1-self.v
                t = integral(lambda b:b**(n/2-1)/sqrt(rho0+self.v*b**n),0,a)
                check("one fluid cosh",cosh(n*sqrt(self.v)*t)-1,2*self.v*a**n/rho0)
        r,m,v = self.fractions(xa)
        check("onset ratio",2*v/(r+m),1+r/(r+m))
        bounds = []
        for limit in LIMITS:
            target = limit*last
            xhit = brentq(lambda x:self.travel(0,x)-target,xa,x0)
            bounds.append(dict(L_over_2chi_min=limit,loop_min_Gly=2*tau*target,
                z_meeting_upper=x0/xhit-1,
                lookback_upper_Gyr=(t0-self.age(xhit))*tau,
                extra_predawn_distance_per_front_Gly=(target-light)*tau,
                max_total_laps=whole/(2*target)))
        return dict(params=self.params, radiation=self.r,vacuum=self.v,
            invariant=self.K, x_acc=xa, z_acc=1/a0-1,
            V_at_onset=2*v/(r+m), V_today=2*self.v/(self.m+self.r),
            age_Gyr=tau*t0, lookback_acc_Gyr=tau*(t0-self.age(xa)),
            recombination_distance_Gly=last*tau,
            hot_origin_to_today_Gly=now*tau,
            max_signal_distance_Gly=whole*tau,
            two_front_loop_at_acc_Gly=2*light*tau,
            two_front_L_over_2chi=light/last,
            circle_radius_deg=degrees(acos(light/last)),
            single_return_loop_at_acc_Gly=light*tau,
            ten_Gly_over_2chi=10/(2*tau*last),
            bounds=bounds)


def main():
    b = Model(CENTRE)
    topo = b.topology()
    ap = []
    for power in (3,4,5):
        model = Model(CENTRE,power)
        model.checks()
        ap.append(model.data())
    stress = []
    for signs in product((-1,1),repeat=4):
        params = tuple(x+s*u for x,s,u in zip(CENTRE,signs,(1.,.015,55.,.5)))
        row = Model(params).topology()
        stress.append({k:row[k] for k in ('params','z_acc','two_front_L_over_2chi',
                                           'circle_radius_deg','max_signal_distance_Gly')})
    ratios = [s['two_front_L_over_2chi'] for s in stress]
    return dict(calibration=topo,distances=ap,corners=stress,
                range_ratio=[min(ratios),max(ratios)],verification=errors)


if __name__=="__main__":
    print(json.dumps(main(),indent=2,allow_nan=False))
