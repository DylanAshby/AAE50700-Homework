function xdot = J2Delaunay(x, mu, J2, RE)

    LD = x(1); GD = x(2); HD = x(3); h = x(4); g = x(5); l = x(6);

    a = (LD^2)/mu;
    e = sqrt(1 - (GD/LD)^2);
    i = acos(HD/GD);
    w = g;
    M = l;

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

    Rl = RM;
    Rg = Rw;
    Rh = 0;
    RL = (2/(n*a))*Ra + ((b^2)/(n*(a^2)*e))*Re;
    RG = -(b/(n*(a^2)*e))*Re + (cos(i)/(n*(a^2)*b*sin(i)))*Ri;
    RH = -(1/(n*(a^2)*b*sin(i)))*Ri;

    LDdot = Rl;
    GDdot = Rg;
    HDdot = 0;
    hdot = -RH;
    gdot = -RG;
    ldot = (mu^2)/(LD^3) - RL;

    xdot = [LDdot; GDdot; HDdot; hdot; gdot; ldot];

end