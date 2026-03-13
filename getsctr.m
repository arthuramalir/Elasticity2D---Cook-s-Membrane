function [sctr]= getsctr(e,IEN)

% initialize
sctr= [];
ndof = 2;

% scatter matrix for regular dof
sctr(1)= (IEN(1,e)-1)*ndof + 1;
sctr(2)= (IEN(1,e)-1)*ndof + 2;

sctr(3)= (IEN(2,e)-1)*ndof + 1;
sctr(4)= (IEN(2,e)-1)*ndof + 2;

sctr(5)= (IEN(3,e)-1)*ndof + 1;
sctr(6)= (IEN(3,e)-1)*ndof + 2;

sctr(7)= (IEN(4,e)-1)*ndof + 1;
sctr(8)= (IEN(4,e)-1)*ndof + 2;

