% =========================================================================
% GRIN-Toolbox demo: user-designed regularized inverse problem
% Script version of App/UserDesign.mlx.
%
% GRIN solves   min_x  1/2*||K*x - y||_2^2 + sum_i lambda_i * R_i(A_i*x)
% Replace K and y below with your own forward operator and measured data,
% then choose the regularization terms (RegTerm), operators (A) and weights (lambda).
% =========================================================================
clear all
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));

K = rand(100);  % set the Kernel matrix, it can be a @ matlab class
y = rand(100,1); % set the observed signal which is a vector or matrix  
%set regularized term as the cell variable RegTerm whose length is defined
% as the number of regularized term. For the time being, 'L1',
% 'L2','L2_1', 'LogBarrier', 'Minus_Entropy','Nuclear'and 'NuclearAW' are provided for RegTerm{.}
% . More regularized functions will be introduced soon.
% Note: for inequality constraint,
% 'Nonneg', Nonnegative Indicator Function, is set as a regularized term.

RegTerm{1} = 'L1';RegTerm{2} = 'Nonneg';

% set the kernel A within regularized function as a cell variable A which can be matrice or @ matlab class and  are set as 1 (identity matrix) in default
% if not manually set.

A{1} = 1; A{2} = 1;


% set regularized parameter as a vector lambda which is set as 1 in default
% if not manually set.  0.001~1 is recommended for lambda.

lambda(1) = 0.01; lambda(2) = 1; 


%% 
NorFac = abs(max(y(:)));
GR_InPara.K = K;
GR_InPara.y = y./NorFac;

GR_InPara.lambda = [lambda];  %  not necessary
GR_InPara.A = A; % not necessary
%-----------------------------------------------------------------------------------------------------------------------
%  If the relative difference of objective value is less than tol for
%  consecutive 'nnt' times or the maximum iteration number 'maxit' is reached,
%  the processing will be over.
% -------------------------------------------------------------------------------------------------------------------
% GR_InPara.maxit = 1000;  % maximal number of iteration % not necessary, 1000 in default
% GR_InPara.tol = 1e-5; %  % not necessary  1e-5 in default
% GR_InPara.nnt = 10;  % not necessary  10 in default
GR_InPara.RegTerm = RegTerm;  
GR_InPara.x0 = ones(100,1);  % Initial x % not necessary
[ GR_Out ] = GRIN_Sovler2(GR_InPara);
xdif = GR_Out.xdif;
objval = GR_Out.objval;
x = GR_Out.x*NorFac;
%% disp
figure,plot(objval),title('Objective Value')
figure,plot(xdif),title('diff')
figure,plot(x) ,title('result')

