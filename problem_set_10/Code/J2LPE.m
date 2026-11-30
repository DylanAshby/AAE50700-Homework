function xdot = J2LPE(x, mu, J2, RE)

    a = x(1); e = x(2); i = x(3); O = x(4); w = x(5); M = x(6);

    E = kepler_E(e, M);
    b = sqrt(1 - e^2);
    n = sqrt(mu/a^3);

    r = a*(1 - e*cos(E));
    z = a*sin(i)*((cos(E) - e)*sin(w) + b*sin(E)*cos(w));

    Ra = ((3*mu*J2*RE^2)/(2*r^4))*((5*z^2/r^2 - 1)*(1 - e*cos(E)) - ...
     2*(z/r)*sin(i)*((cos(E) - e)*sin(w) + b*sin(E)*cos(w)));
    Re = ((3*mu*J2*RE^2*a)/(2*r^4))*((5*z^2/r^2 - 1)*(-cos(E) + (e*sin(E)^2)/(1 - e*cos(E))) - ...
     2*(z/r)*sin(i)*(-(sin(E)^2*sin(w))/(1 - e*cos(E)) - sin(w) + ...
     (b*sin(E)*cos(E)*cos(w))/(1 - e*cos(E)) - (e*sin(E)*cos(w))/b));
    Ri = -((3*mu*J2*RE^2*a)/(r^4))*(z/r)*cos(i)*((cos(E) - e)*sin(w) + b*sin(E)*cos(w));
    RM = ((3*mu*J2*RE^2*a)/(2*r^4))*((5*z^2/r^2 - 1)*(e*sin(E))/(1 - e*cos(E)) - ...
     2*(z/r)*sin(i)*(-sin(E)*sin(w) + b*cos(E)*cos(w))/(1 - e*cos(E)));
    Rw = -((3*mu*J2*RE^2*a)/(r^4))*(z/r)*sin(i)*((cos(E) - e)*cos(w) - b*sin(E)*sin(w));

    adot = (2/(n*a))*RM;
    edot = ((b^2)/(n*(a^2)*e))*RM - (b/(n*(a^2)*e))*Rw;
    idot = (1/(n*(a^2)*b*sin(i)))*(cos(i)*Rw);
    Mdot = n - (2/(n*a))*Ra - ((b^2)/(n*(a^2)*e))*Re;
    wdot = (b/(n*(a^2)*e))*Re - (cos(i)/(n*(a^2)*b*sin(i)))*Ri;
    Odot = (1/(n*(a^2)*b*sin(i)))*Ri;

    xdot = [adot; edot; idot; Odot; wdot; Mdot];

end