% =========================================================================
% GRIN-Toolbox demo: 2D Laplace NMR smooth inversion (T2-T2 example)
% Script (non-GUI) version of the "2D Laplace NMR Smooth Inversion" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/ILTSmTest.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================

%  last revision: Enping Lin 20220312
%  2D Laplace NMR Smooth Reconstruction
clear all,close all
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
%% ====================== input data ==================================


load ILTSmTest.mat % load struct variable GRIN_In with fieldname 'v1', 'v2' and 'y'
v1 = GRIN_In.v1 ;
v2 = GRIN_In.v2;
y = GRIN_In.y;
%% ======================= Parameter setting ===========================
K1Para = struct;
K1Para.Model = 'T2'; 
K1Para.Spaced = 1; % 0 for linear, 1 for logarithm
K1Para.Num = 32; % the number of atoms
K1Para.ns = 1e-3;
K1Para.ne = 1e-1;
v1 = v1(:);

K2Para = struct;
K2Para.Model = 'T2'; 
K2Para.Spaced = 1; % 0 for linear, 1 for logarithm
K2Para.Num = 32; % the number of atoms
K2Para.ns = 1e-3;
K2Para.ne = 1e-1;
v2 = v2(:);
if K1Para.Spaced
  K1Para.Range = logspace(log10(K1Para.ns),log10(K1Para.ne),K1Para.Num);
else 
  K1Para.Range = linspace(K1Para.ns,K1Para.ne,K1Para.Num);
end  
switch K1Para.Model
    case 'D'
       K1 = exp(-v1*K1Para.Range);
       K1Para.Unit = 'm^2s^(-1) '; 
       K1Para.label = 'D';
    case 'T1' 
       K1 = 1-2*exp(-v1*1./(K1Para.Range));     % revised 20220325
       K1Para.Unit = 's'; 
       K1Para.label = 'T_1';
    case 'T2'
       K1 = exp(-v1*1./(K1Para.Range));  
       K1Para.Unit = 's'; 
       K1Para.label = 'T_2';
end

if K2Para.Spaced
  K2Para.Range= logspace(log10(K2Para.ns),log10(K2Para.ne),K2Para.Num);
else 
  K2Para.Range = linspace(K2Para.ns,K2Para.ne,K2Para.Num);
end  
switch K2Para.Model
    case 'D'
       K2 = exp(-v2*K2Para.Range);
       K2Para.Unit = 'm^2s^(-1) '; 
       K2Para.label = 'D';
    case 'T1' 
       K2 = 1-2*exp(-v2*1./(K2Para.Range));     % revised 20220325
       K2Para.Unit = 's'; 
       K2Para.label = 'T_1';
    case 'T2'
       K2 = exp(-v2*1./(K2Para.Range)); 
       K2Para.Unit = 's';    
       K2Para.label = 'T_2';
end


cpnr = 0.1; % Default : the ratio of the number of PC to the number of components for SVD compression
contourlevel = 30; % Default: the number of levels for result contour show 
maxit = 5000; % default   
% tol = 1e-5;  % default,  % revised 20220516
   %%  --------------------- GRIN --------------------------------
   
K = kron(K2,K1);
y = y(:);
NorFac = max(y);
y = y./NorFac;
% ------- SVD Compression for accelerated reconstruction --------------------
cpn = round(cpnr*size(K,1));
[u,s,v] = svd(K,'econ');
cpn = round(cpnr*size(s,1));
u = u(:,1:cpn);
y = u'*y;
K = u'*K; 
A = 1;
GR_InPara.K = K;
GR_InPara.y = y;
GR_InPara.lambda = [0.0001];
GR_InPara.A = {A};
GR_InPara.mu = 1;
GR_InPara.maxit = maxit;
% GR_InPara.tol = tol;  % revised 20220516
GR_InPara.RegTerm = {'L2','Nonneg'};    %        
[ GR_Out ] = GRIN_Sovler2( GR_InPara);
xdif = GR_Out.xdif;
objval = GR_Out.objval;
x = GR_Out.x;
x =x*NorFac; 
X = reshape(x,size(K1,2),size(K2,2) ); 
%% ==================== display ================================
 figure,contour( K2Para.Range,K1Para.Range,X,contourlevel),colorbar %T2,Dshift,     K2Para.Range,K1Para.Range,
% title('result');
set(gca,'linewidth',1,'fontweight','bold'), % revised 20220406
xlabel([ K2Para.label,' (',K2Para.Unit,')']),ylabel( [K1Para.label,' (',K1Para.Unit,')']); 
set(gca,'XScale','log','YScale','log');


%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.LSpec = X;   %  
GRIN_Out.D1Kernel =K1Para;
GRIN_Out.D2Kernel =K2Para;
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = '2D Laplace NMR Smooth Reconstruction';