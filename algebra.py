"""Exact verification of the fourth-order lower bound after moment reduction."""
import sympy as sp
from math import comb

def need(test):
    if not test:
        raise ArithmeticError('identity failed')

def check():
    # One indeterminate R for the mean of dn squared, and b for the ground mode.
    R,b=sp.symbols('R b')
    h=(b-1)*(3-b)/(b*(2-b))
    omega=1+h
    c=omega+2*(3/b-2+h)
    alpha=1-b
    M=[1,R]
    for j in range(1,5):
        M.append((2*j*omega*M[j]-(2*j-1)*h*M[j-1])/(2*j+1))
    def avg(offset,power):
        return sum(comb(power,i)*alpha**(power-i)*b**i*M[i+offset]
                   for i in range(power+1))
    S=M[2]-R**2
    g=M[2]/R
    p=avg(0,2)/2
    A=3*avg(1,2)-2*R*p
    k=-6*alpha*b+(2*g-4*omega)*b**2
    T=(-8*omega+4*g)*(M[3]-g*M[2])+6*(M[4]-g*M[3])
    V=(-A*k/4-S*k**2/8-b**4*T/8-3*avg(0,4)/16+p**2/2
       -3*avg(1,4)/(4*c))/R
    # V = P + Q R + U (R-h/R). Extract the Laurent coefficients.
    linear=sp.Poly(sp.cancel(R*V),R)
    need(linear.degree()==2)
    P=linear.nth(1)
    U=-linear.nth(0)/h
    Q=linear.nth(2)-U
    x=sp.Symbol('x')
    den=5040*(1+x)**6*(2+x)**2
    polys=[]
    for term,factor in [(P-sp.Rational(17,63),den*(x+2)/x),
                        (Q,den*(3*x+4)/(3*x+2)),(U,den*(3*x+4)/(3*x+2))]:
        z=sp.cancel(term).subs(b,(2+3*x)/(2+2*x))
        poly=sp.Poly(sp.cancel(factor*z),x)
        need(poly.degree()==8 and all(v>0 and v.is_Integer for v in poly.all_coeffs()))
        polys.append(list(reversed(poly.all_coeffs())))
    print('positive coefficient vectors in ascending degree')
    for a in polys:print(*a)
    return polys

def small():
    m,s=sp.symbols('m s')
    K=1+m/4+9*m**2/64
    E=1-m/4-3*m**2/64
    R=E/K
    eps2=K**4*(((4-2*m)*R+m-1)/3-R**2)/4
    rho=K**2*(2-m+2*sp.sqrt(1-m+m*m))/4
    need(sp.series(eps2,m,0,3).removeO()==m**2/32)
    need(sp.series(rho-1-9*eps2,m,0,3).removeO()==0)
    a=s*(1-s)
    correction=(sp.Rational(1,2)+3*a)/4-1-9*s+sp.Rational(9,4)*((1-2*a)/6+4*a)
    need(sp.expand(correction)==-sp.Rational(1,2)-9*s*s)
    print('small-tilt coefficient',sp.expand(correction))

if __name__=='__main__':
    check()
    small()
