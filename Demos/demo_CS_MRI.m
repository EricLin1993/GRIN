% =========================================================================
% GRIN-Toolbox demo: Compressed sensing MRI reconstruction
% Script (non-GUI) version of the "Compressed Sensing MRI Reconstruction" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/CSMRITest.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================

%  last revision: Enping Lin 20220312
% Compressed Sensing Undersampled MRI Reconstruction
%% Input data
clc;clear;%close all;
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
  %  sampling matrix: mask, entry 0 for unsampling, 1 for sampling  
% load UndersampleMRIData.mat  %  load undersample MRI data (vectorization): y 



load CSMRITest.mat % load struct variable GRIN_In with fieldname 'y' and 'mask'
% 'y': Type:vector, content: vectorized Under-sampled MRI data
% 'mask': Type:matrix, content: sampling matrix  entry 0 for unsampling, 1 for sampling

 y = GRIN_In.y; 
 mask = GRIN_In.mask;



figure, imshow(mask),title('sampling mask ')

%%  ================ parameter setting ============================

filterType = 'Haar';  %default  option: Daubechies,Haar,Beylkin,Coiflet,Symmlet,Vaidyanathan,Battle
filterSize = 4; %default
wavescale = 4;  %default
lambda = 0.01; % default
DM = 0; % default.  display model: 0 for real part, 1 for imaginary part and 2 for abs
maxit = 100; % default  
% tol = 1e-5;  % default,  % revised 20220516
%% ==================== GRIM ===============================
[row,column] = size(mask);
K =  Fu_downsample(mask,row,column);
complex_yes = ~isreal(y); 
psi = Rice_Wavelet(row,column,wavescale,filterType, filterSize,complex_yes);  %  wavelet operator

GR_InPara.K = K;
GR_InPara.y = y;
GR_InPara.lambda = lambda;
GR_InPara.A = {psi};
GR_InPara.mu = 1;
% GR_InPara.tol = tol;
GR_InPara.maxit = maxit;
GR_InPara.RegTerm = {'L1'};
GR_InPara.Lxp = ImInv(mask,GR_InPara.mu);

[ GR_Out ] = GRIN_Sovler2( GR_InPara);

x = GR_Out.x;
xdif = GR_Out.xdif;
x_real = real(x);
x_real = x_real./max(x_real(:));
x_imag = imag(x);
x_imag = x_imag./max(x_imag(:));
x_abs = abs(x);
x_abs = x_abs./max(x_abs(:));

%% ========================= Display =============================

switch DM
    case 0
        x_disp = x_real;
    case 1
        x_disp = x_imag;
    case 2
        x_disp = x_abs;
end
figure, imshow(x_disp),title('Reconstructed')

%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.x = x;    
GRIN_Out.x_real = x_real;
GRIN_Out.x_imag = x_imag;
GRIN_Out.x_abs = x_abs;
GRIN_Out.mask = mask;
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = ' Compressed Sensing Undersampled  MRI Reconstruction';