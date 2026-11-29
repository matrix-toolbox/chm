function H = A11_star()
% ------------------------------------------------------------------------------
% 2026-10-15
% name[at]cft.edu.pl : name = w.bruzda (Wojciech Bruzda)
% a new isolated CHM of size 11 found analytically with help of Claude when searching for "Hadamard-fractals"
% ------------------------------------------------------------------------------
% d(A11_star) = 0 by the degree-eight modular certificate (det J_100 = 42 mod 223)
% |Lambda(A11_star)| = 45
%
% t + 1/t = -5/3 is rational and nonintegral
% -->  t is not a root of unity and A11_star is not equivalent to any BH(11, q)
% ------------------------------------------------------------------------------
% A11_star is the m = 5 member of the conference-graph family: H_conference(5) reproduces this matrix
% ------------------------------------------------------------------------------

  r  = sqrt(181);
  t  = (-5 + 1i*sqrt(11)) / 6;
  be = (-1 - 1i*sqrt(11)) / 2;

  u = (5 - r)/12;
% u is the admissible root of 12*u^2 - 10*u - 13 = 0
% which comes from the vanishing real Gram determinant of the three unit-circle points 1, x and y
% the other quadratic root exceeds 1 and u = -5/6 is the spurious linear factor

  v = (r - 3)/12;
  w = (r - 25)/12;
  s = sqrt(1 - u^2);
  x = u - 1i*s;                             % = (5-r)/12 - i*sqrt((5r-31)/72)
  y = v + 1i*(u*v - w)/s;                   % = (r-3)/12 + i*sqrt((3r-23)/72)

  c = be / (y + 2 + 2*x);
  b = c*x;
  d = c*y;

  cs = @(a) a(mod ((0:4)' - (0:4), 5) + 1); % circ(a)_{ij} = a_{i-j mod 5}
  A  = cs ([t 1 t t 1]);
  B  = cs ([d c b b c]);

  H = [1,            ones(1,5),  ones(1,5)
       ones(5,1),    A,          B
       ones(5,1),    t*conj(B),  A];

end
