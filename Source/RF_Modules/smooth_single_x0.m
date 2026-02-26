%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% smooth
% smooths radar data given a set of parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [filtered_radar_data] =smooth_single_x0(parameters,radar_data)

%% Initialize Parameters & Output -----------------------------------------



% Initialize Parameters
L = parameters.L;
c = parameters.c;
c2 = parameters.c2;
maxit = parameters.pcg.maxit; % for pcg
tol = parameters.pcg.tol;
s=parameters.start;
% Initialize Output
RD=radar_data.output(:,:,s:end,1);
clear radar_data
fprintf("Initialize output...")
tic
g=size(RD);
%g=[g(1:3),1];
filtered_radar_data = single(zeros(g)); %single
toc
fprintf("DONE.\n")

%% Create Laplacian Matrix ------------------------------------------------
fprintf("Generating laplacian matrix...")
tic
[ny,nx,T,~] = size(RD);
[~,~,D] = laplacian_single([ny,nx],{'NN','NN'});
%disp(size(D));
%disp(D);
toc
%T=s+1;
%% Generate Penalty ------------------------------
fprintf("Generating penalty matrix...")
tic
P = c*D'*D;
clear D
toc
fprintf("DONE.\n")
%% Initial Step
fprintf("Smoothing first frame...\n")
current_radar_frame = single(squeeze(RD(:,:,1,1)))./100-100; % Undoes stretch
disp(size(current_radar_frame))

R0 = P+speye(size(P,1));
fprintf("Computing preconditioner...")
L = ichol(R0,struct('michol','on'));
fprintf("DONE.\n")
fprintf("Implementing preconditioned conjugate gradient method...\n")
tic
disp(size(sparse(single(current_radar_frame(:)))));
x = pcg(R0,sparse(single(current_radar_frame(:))),tol,maxit,L,L');%R0\(R0'\current_radar_frame(:));
toc
fprintf("DONE. The relative residual is "+norm((sparse(single(current_radar_frame(:)))-R0*x))/norm(sparse(single(current_radar_frame(:))))+"\n")
clear R0
clear L
filtered_radar_data(:,:,1,1) = reshape(x,[ny,nx]);

R = P+(c2+1).*speye(size(P,1));
fprintf("Computing preconditioner for remaining frames...")
L = ichol(R,struct('michol','on')); % preconditioner
fprintf("DONE.")
clear P;


%% Perform Smoothing using Bayesian Filter -------------------------------
fprintf("Smoothing done for frame "+1+"\n")   
    
for t = 2:T
   
current_radar_frame = single(RD(:,:,t,1))./100-100+c2.*single(squeeze(filtered_radar_data(:,:,t-1,1)));
tic
x = pcg(R,sparse(current_radar_frame(:)),tol,maxit,L,L',x);%R\(R'\current_radar_frame(:));
toc
fprintf("The relative residual is "+norm((sparse(single(current_radar_frame(:)))-R*x))/norm(sparse(single(current_radar_frame(:))))+"\n")
filtered_radar_data(:,:,t,1) = reshape(x,[ny,nx]);

    
fprintf("Smoothing done for frame "+t+"\n")

        
end

%filtered_radar_data = filtered_radar_data;

end