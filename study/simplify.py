from sympy import symbols, expand, I, im, factor, Rational as Q
t,n=symbols('t n',real=True)
z=t*n
R=t+I*n; z1=z+I
u=(t-I)/((1+n)*(1+t*t))
W=z*(t-I*n)/(t*t+n*n)
for key,w in [
 ('p0',(-R-3*z1+4*I)*u/8),
 ('p0ss',(-z/8-I*W/4)*u**2*(1+t*t)),
 ('dz',-W*(R+I)*u/2),
 ('p1ss',-z*(2*R+z1+3*I)*u**2/24),
 ('p2ss',2*(9*R**2+38*R*z1-32*I*R+25*z1**2-16*I*z1)*u**2/384),
 ('p1sss',(z+3*I*W)*u**3*(1+t*t)/24),
 ('p2sss',2*(3*R+z1+8*I)*u**3*(1+t*t)/192)
]:
 print(key, factor(im(w.expand())))
