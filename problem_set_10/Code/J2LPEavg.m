function xdot = J2LPEavg(x, mu, J2, RE)

    a = x(1); e = x(2); i = x(3);

    b = sqrt(1 - e^2);
    n = sqrt(mu/a^3);

    CJ2 = (mu*J2*RE^2)/(4*(a^3)*(b^3));

    adot = 0;
    edot = 0;
    idot = 0;
    Mdot = n + ((3*CJ2)/(n*(a^2)))*(3*(cos(i)^2) - 1);
    wdot = ((3*CJ2)/(n*(a^2)*b))*(5*(cos(i)^2) - 1);
    Odot = -((6*CJ2*cos(i))/(n*(a^2)*b));

    xdot = [adot; edot; idot; Odot; wdot; Mdot];

end