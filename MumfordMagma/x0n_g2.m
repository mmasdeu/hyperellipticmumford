

load "init_data_regulator.m";
levels := [ 22, 23, 26, 28, 29, 31, 37, 50];
curves := [X0NQuotient(N, []) : N in levels];
for i in [1..#levels] do
  levels[i];
  RankBounds(Jacobian(curves[i]));
end for;
//reg_data := [*  reg_data_g2r2(C) : C in curves *];
