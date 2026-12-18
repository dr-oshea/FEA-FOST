%% Simple 2D single element testing.

% This script runs the nonlinear finite element program where the strain
% energy function and corresponding constitutive law is described by the 
% work submitted by A/Prof. Mario Attard and Daniel O'Shea in 2018. The 
% program uses the Initial or Secant Gradient Method to iteratively solve a
% nonlinear hyperelasticity problem in 2D/3D subject to given applied nodal 
% loads and constraints

% Author:   Daniel O'Shea   < d.oshea@unsw.edu.au >
% Created:  16 March 2018

% Update: 20 April 2023
% Modified to include a closed form Tangent stiffness method, following
% publication of Myocardium paper in 2022.

%%                             Preliminary

% Clear the workspace
clc
clear
close all

MAT = 4;    % 1 = specify isotropic, 2 = specify orthotropic, 3 = known sets of properties
MIXED = 0;  % use incompressible formulation

fprintf('\n   Commencing Nonlinear FE Analysis Program');
fprintf('\n');

% Start Timer:
tic

%%                           Define the problem

% This section defines the geometry of the continuum, the discretisation,
% the material properties, and the boundary conditions (loads and
% constraints)

% Dimension of problem: Type of Element used
elementType = 1;           % Type of element: 1 = 2D quad, 2 = 3D Brick

% Geometry
Lx = 1;       % [mm]
Ly = 1;       % [mm]

% Discretisation
meshDivisions = 1;

% Material Properties
E = 1;
v = 0.499;
input.model = [3, E, v];    % SVK isotropic

PLANAR = 1; % 1 = Plane stress, 2 = Plane strain;

% Specified final loading (Force OR Stress used, depending on problem)
w = 1;
numLoadSteps = 10;

% Solution procedure options
GRAD = 3;       % gradient method used (3 = tangent stiffness)
QUASI_ITER = 1; % number of iterations before new tangent stiffness calculation
TOL_equilibrium = 10^-8; % tolerance on equilibrium 
maxMod = 10;    % maximum number of process "modifications" before exiting
maxIter = 1000;  % maximum number of iterations before exiting 
PROG = 0;       % display progress bars (this works! - set 0 to not show)

SolverOptions.lineSearchOptions.use = 1;
SolverOptions.lineSearchOptions.method = "Quadratic Expansion";
SolverOptions.lineSearchOptions.tolerance = 0.8;    % set between 0.5 and 0.8
SolverOptions.lineSearchOptions.maxSearch = 15;
SolverOptions.MIXED = 0;

%%                           Generate input arrays
fprintf('\n   Determining Input Information...');

% Array storing all nodal values
input.ND = [1 0 0; 2 Lx 0; 3 0 Ly; 4 Lx Ly];

% Array storing all element connectivity
input.EL = [1 1 1 2 4 3 0];

% Array storing all boundary conditions
input.CON  = [1 0 0; 3 0 1];
input.LOAD = [2 w*Ly/2 0; 4 w*Ly/2 0];

% Array storing element information
[dofPerNode, nodesPerElem, strainComps] = input_info(elementType);

% Additional info
nNodes = size(input.ND,1);      % total nodes in defined problem
totalDOFs = nNodes*dofPerNode;  % total degrees of freedom in defined problem
nElems = size(input.EL,1);      % total elements in defined problem

% This is the end of pre-processing.

%% Display details of defined elasticity problem
fprintf('\n   Problem Generated.');
fprintf('\n');
fprintf('\n   Summary of Problem:');
fprintf('\n      Body width  = %.2f mm',Lx);
fprintf('\n      Body height = %.2f mm',Ly);
fprintf('\n      Constraints:');
fprintf('\n      Loading:');
fprintf('\n');
fprintf('\n   Summary of Discretisation:');
if elementType == 1
    fprintf('\n      2D Bilinear Quadrilateral Elements');
elseif elementType == 2
    fprintf('\n      3D Hexahedral Elements');
end
fprintf('\n      Number of Nodes:          %i',size(input.ND,1));
fprintf('\n      Number of Elements:       %i',size(input.EL,1));
fprintf('\n      Total Degrees of Freedom: %i',totalDOFs);
fprintf('\n');
fprintf('\n');


%%                           Plot of Discretisation

% This section produces a plot of the discretised mesh and applied boundary
% condtitions (appropriated from open-source code)

fig = figure;
set(fig,'Name','FEM Problem Mesh','NumberTitle','off');
plotDiscretisation(input,0,elementType)

%%                         Determine Initial Gradient

% This section determines the initial gradient of the elasticity problem.
% This is equivalent to the tangent stiffness matrix of each element 
% evaluated in the region of infinitesimal displacement gradients

fprintf('\n   Determining Initial Stiffness Matrix...');

K0 = Assemble_Initial_Stiffness(input,elementType,nodesPerElem,dofPerNode);

fprintf('\n   Completed.');
fprintf('\n');
fprintf('\n   Summary of Initial Stiffness Matrix:');
fprintf('\n      Total size:             %i x %i',dofPerNode*size(input.ND,1),dofPerNode*size(input.ND,1));
fprintf('\n      Total entries:          %i',(dofPerNode*size(input.ND,1))^2);
fprintf('\n      Total non-zero entries: %i',nnz(K0));
fprintf('\n');


%%                   Define Incremental Load Vector

% This section generates the final load vector based on input conditions,
% before using this to determine the global incremental load vector

fprintf('\n   Constructing incremental load vector...');

% Number of load steps
fprintf('\n      Total load steps:     %i',numLoadSteps);

% Final Load Vector
finalLoad = Final_Load_Vector(input);
fprintf('\n      Final load vector constructed');
fprintf('\n      Maximum Load:         %.3f N',max(max(input.LOAD(:,2:end))));

% Initial Load Vector
initialLoad = 0.*finalLoad;

% Incremental load vector
DeltaP = (1/numLoadSteps).*(finalLoad - initialLoad);
fprintf('\n      Incremental load vector determined');
fprintf('\n');
maxInc = max(max(input.LOAD(:,2:end)))/numLoadSteps;

%%                     Commence Iterative Process

% Determine vector of unconstrained degrees of freedom
freeDOFs = Apply_Constraints(input);


%%                         Solve elasticity problem

% This section iteratively estimates the displacement solution at each
% defined load step until specified convergence limits are met

fprintf('\n   SOLVING THE ELASTICITY PROBLEM')
fprintf('\n')
if GRAD == 0
    fprintf('\n   "Initial Stiffness Method" \n');
elseif GRAD == 1
    fprintf('\n   "Secant Stiffness Method"  \n');
elseif GRAD == 2
    fprintf('\n   "Finite Difference Tangent Stiffness Method" \n');    
elseif GRAD == 3
    % Use of tangent stiffness method requires closed form representation
    % of PK2 stress tensor and Tangent elasticity tensor in script
    % "Get_S_CC.m"
    fprintf('\n   "Tangent Stiffness Method" \n');    
end

% Allocate initial displacement and load vectors (zero vectors)
storeDisps = zeros(totalDOFs,numLoadSteps);
Q0   = zeros(totalDOFs,1);
storeLoads = zeros(totalDOFs,numLoadSteps);
Pest = zeros(totalDOFs,numLoadSteps);

% Solution tolerance
fprintf('\n   Solution Tolerance: %.0d',TOL_equilibrium)
fprintf('\n')

% Iterative Process:
maxTar = maxInc;

Beta = zeros(maxMod,1);
Phi = zeros(totalDOFs,maxMod);
NEW_TANG = 0;
FAIL = 0;
Kp = zeros(totalDOFs,totalDOFs);

% For each load step
n = 1; newAttempt = 0;
targetLoad = initialLoad;
maxNewAttempts = 3;

while norm(targetLoad) <= norm(finalLoad)
% while n <= numLoadSteps
    fprintf('\n\n   COMMENCING LOAD STEP #%i',n);
    
    % Initial Guess = previous known solution
    if n == 1
        Q = Q0;
        P = initialLoad;
    else
        Q = storeDisps(:,n-1);     % previous known vector
        P = storeLoads(:,n-1)';    % previous known vector
    end
    
    % Targeted Load Vector = previous known + deltaP
    targetLoad = P + DeltaP;
    fprintf('\n      Norm of current target load:   %.5f', norm(targetLoad));
    fprintf('\n      Norm of final target load:     %.5f', norm(finalLoad));

    % Initial Stiffness
    if GRAD == 0 || (GRAD == 2 && n == 1) || (GRAD == 3 && n == 1)
        K = K0;
    
    % Secant Stiffness
    elseif GRAD == 1
        fprintf('\n      Assembling secant stiffness matrix...')
        K = Assemble_Secant_Stiffness(Q,input,elementType,nodesPerElem,dofPerNode);
        
    % Finite Difference Tangent Stiffness
    elseif GRAD == 2 && NEW_TANG == 0
        fprintf('\n      Assembling approximated tangent stiffness matrix...')
        hwb    = waitbar(0,'Assembly process ...');
        set(hwb,'Name','Approximating Tangent Stiffness Matrix');
        indj = 1;
        eta = 10^-3;
        for j = 1:totalDOFs
            if j>(indj*10)
                waitbar(j/totalDOFs,hwb,[num2str(floor(100*j/totalDOFs)) ' % assembly ...']);
                indj=indj+1; 
            end
            if j==totalDOFs
                waitbar(j/totalDOFs,hwb,' assembly finished ');
                disp(['     K assembly: ' num2str(i) ' dofs - complete']);  
            end
            signQ = 1;
            if Q(j) < 0; signQ = -1; end
            h = sqrt(eta)*max(abs(Q(j)),1)*signQ;
            Qj = Q(j);
            Q(j) = Q(j) + h;
            h = Q(j) - Qj;
            Pj = SolveP(Q,input,nodesPerElem);
            for i = 1:totalDOFs
                K(i,j) = (Pj(i)-P(i))/h;
            end
            Q(j) = Qj;
        end
        NEW_TANG = 1;
        close(hwb);
        if n == 30
            hello = 1;
        end
        
    elseif (GRAD == 3 && n > 1)
        fprintf('\n      Assembling TANGENT stiffness matrix...')
        K = Assemble_Tangent_Stiffness(Q,input,elementType,nodesPerElem,dofPerNode,PROG);

    end

    % Output information regarding stiffness matrix in use:
    fprintf('\n      Information regarding stiffness matrix:');
    fprintf('\n         Determinant   = %.2e',det(K(freeDOFs,freeDOFs)));
    fprintf('\n         Condition No. = %.2e',condest(K(freeDOFs,freeDOFs)));
    fprintf('\n         Symmetry      = %.2e',norm(full(K-K.')));
    fprintf('\n');
    
    Kp = K; % Store previous stiffess matrix
   
    % Perform nonlinear iterative process to reach a solution...
    % PROG controls the solution procedure used
    if MIXED == 1
       lambda = 0;
       [Q,P,FAIL,iter,normR] = NonlinearIteration(input,Q,P,targetLoad,K,freeDOFs,totalDOFs,nodesPerElem,TOL_equilibrium,maxIter,maxMod,PROCMOD,QUASI_ITER,FAIL,PROG,SolverOptions);
    else
       [Q,P,FAIL,iter,normR] = NonlinearIteration(input,Q,P,targetLoad,K,freeDOFs,totalDOFs,nodesPerElem,TOL_equilibrium,maxIter,maxMod,0,QUASI_ITER,FAIL,PROG,SolverOptions);  
    end
   
    
    % If program completed current load step
    if FAIL == 0

        % Store converged displacement solution
        storeDisps(:,n) = Q;

        % Store target load vector
        storeLoads(:,n) = targetLoad;

        % Store internal load vector
        Pest(:,n) = P;

        fprintf('\n');
        fprintf('\n      Completed.') 
        fprintf('\n      Total iterations:       %i',iter);
        fprintf('\n      Final norm(R):          %.2d',normR);
        fprintf('\n      Max. Displacement:      %.3f mm = %.2f%% of original length',max(full(Q)),max(full(Q))/Lx*100);
        fprintf('\n\n');
        
        if newAttempt ~= 0
            % Reset counter and return load increment to initial definition
            newAttempt = 0;
            DeltaP = (1/numLoadSteps).*(finalLoad - initialLoad);
        end

    end
    
    % if program failed, try an improved method
    if FAIL == 1
        if GRAD == 0 
            GRAD = 1; 
            fprintf('\n   SWITCHING TO SECANT STIFFNESS METHOD')
        
        elseif GRAD == 1 || (GRAD == 3 && newAttempt >= maxNewAttempts)
            GRAD = 2; 
            fprintf('\n   SWITCHING TO FINITE DIFFERENCE TANGENT STIFFNESS METHOD')
            n0 = n;
            
        elseif GRAD == 2 && n0 ~= n
            n0 = n;
            NEW_TANG = 0; 
            fprintf('\n   CALCULATING NEW TANGENT STIFFNESS')
            
        elseif GRAD == 2 && n0 == n
            FAIL = 2;
            fprintf('\n   FINITE DIFFERENCE TANGENT STIFFNESS METHOD INSUFFICIENT')

        elseif GRAD == 3
            % Half the load step increment for a re-try
            DeltaP = 0.5*DeltaP;
            newAttempt = newAttempt + 1;
            
        end
        n = n - 1;
    end
    
    % if program fails on tangent stiffness method, exit program
    if FAIL == 2
        fprintf('\n');
        fprintf('\n   Exiting Process Prematurely...');
        fprintf('\n      Successful Load Steps: %i',n-1);
        fprintf('\n      Percentage Complete:   %.2f%%',(n-1)/numLoadSteps*100);
        fprintf('\n');
%         outputExit;    % dump info if program failed
        break;      % exit process if last load step failed 
    else
    
    % Prepare for next load step
    n = n + 1;
    FAIL = 0;
    
    end
end

% Only consider part of solution that converged and satisfied equilibrium
if n < numLoadSteps
    numLoadSteps = n-1; % new max load
end
storeDisps = real(storeDisps(:,1:numLoadSteps));
storeLoads = storeLoads(:,1:numLoadSteps);

fprintf('\n   NON-LINEAR ELASTICITY PROBLEM COMPLETED.');
fprintf('\n');
elapsedTime1 = toc;
fprintf('\n   Time to Complete:  %.3f seconds',elapsedTime1)
fprintf('\n');

%%                      Post-processing of Results

% This section runs an algorithm which returns arrays storing various
% deformation and stress tensors at each node (plus centre) of each
% element. This can later be used for plotting results

fprintf('\n   Commencing Post Processing...')

% Choose elements to analyse
elementsToAnalyse = input.EL(:,1);    % all elements

% Run post processing (returns deformation and stress vectors)
if elementType == 1
    [F,~,~,~,PK2,tau,PK1,~] = postNonlin_2D(input,storeDisps,storeLoads,elementsToAnalyse);
elseif elementType == 2
    [F,~,~,~,PK2,tau,sig,PK1,~] = postNonlin_3D(input,storeDisps,storeLoads,elementsToAnalyse);
end
elapsedTime2 = toc;
fprintf('\n   Completed!')
fprintf('\n   Time to Complete:  %.3f seconds',elapsedTime2-elapsedTime1)
fprintf('\n');

%%                      Plotting of Results

% End game - would be nice to plot changing displacement/stress contour
% plots as load step progresses (use app designer)

fprintf('\n   Plotting deformed configurations at each load step...');
fprintf('\n');

coords0 = input.ND;
def = [zeros(size(input.ND,1),1) reshape(storeDisps(:,end),dofPerNode,size(input.ND,1))'] + coords0;
xMin = min([min(input.ND(:,2)),min(def(:,2))]);
xmax = max([max(input.ND(:,2)),max(def(:,2))]);
yMin = min([min(input.ND(:,3)),min(def(:,3))]);
ymax = max([max(input.ND(:,3)),max(def(:,3))]);
if elementType == 2
    zmin = min([min(input.ND(:,4)),min(def(:,4))]);
    zmax = max([max(input.ND(:,4)),max(def(:,4))]);
end

M(numLoadSteps) = struct('cdata',[],'colormap',[]);

% Plot Deformed Shapes
for load = numLoadSteps:-max(factor(numLoadSteps)):1

    Q = storeDisps(:,load);

    Qmap = reshape(Q,dofPerNode,size(input.ND,1))';

    input.ND(:,2:end) = coords0(:,2:end) + Qmap;

    fig = figure;
    fig.Visible = 'off';
    str = sprintf('FEM Solution: Load Step #%i',load);
    set(fig,'Name',str,'NumberTitle','off');
    plotDiscretisation(input,0,elementType);
    xlim([xMin xmax])
    ylim([yMin ymax])
    if elementType == 2
        zlim([zmin zmax]);
    end
    drawnow
    M(load) = getframe;

end
input.ND = coords0; % reset the input data to original coordinates
fig.Visible = 'on';

% Produce animation of deformed shape
movie(M(numLoadSteps:-max(factor(numLoadSteps)):1),10)

%% plot Stress v Stretch

fprintf('\n   Plotting stress vs stretch curve...');
fprintf('\n');

nGradientComponents = dofPerNode * dofPerNode;
xMin = min(input.ND(:,2));
yMin = min(input.ND(:,3));
spacing = (Lx-xMin)/meshDivisions;

% node to plot stress v stretch at
if elementType == 1
    node = 4;
elseif elementType == 2
    % node = find(input.ND(:,2)==Lx/2 & input.ND(:,3)==Ly/2 & input.ND(:,4)==Lz/2);
    node = find(input.ND(:,2)==Lx & input.ND(:,3)==Ly & input.ND(:,4)==Lz);
end

storeF = zeros(numLoadSteps,nGradientComponents);
storeTau = zeros(numLoadSteps,nGradientComponents);
storePK1 = zeros(numLoadSteps,nGradientComponents);
storePK2 = zeros(numLoadSteps,nGradientComponents);

connectedElements = zeros(nodesPerElem,2);
for load = 1 : numLoadSteps
    
    % This could be improved by using another loop and arrays..
    i = 0;
    for localNode = 1 : nodesPerElem
        iElement = find(input.EL(:,2+localNode) == node);
        if isempty(iElement) ~= 1
            i = i + 1;
            connectedElements(i,:) = [iElement, localNode];
        end
    end
    numConnected = i;

    % Get F components
    values = zeros(numConnected,1);
    for component = 1 : nGradientComponents
        for element = 1 : numConnected
            localNode = connectedElements(element,2);
            values(element) = F(element,nGradientComponents*(localNode-1)+component,load);
        end
        storeF(load,component) = mean(values);
    end

    % Get tau components
    values = zeros(numConnected,1);
    for component = 1 : nGradientComponents
        for element = 1 : numConnected
            localNode = connectedElements(element,2);
            values(element) = tau(element,nGradientComponents*(localNode-1)+component,load);
        end
        storeTau(load,component) = mean(values);
    end

    % Get PK1 components
    values = zeros(numConnected,1);
    for component = 1 : nGradientComponents
        for element = 1 : numConnected
            localNode = connectedElements(element,2);
            values(element) = PK1(element,nGradientComponents*(localNode-1)+component,load);
        end
        storePK1(load,component) = mean(values);
    end

    % Get PK2 components
    values = zeros(numConnected,1);
    for component = 1 : nGradientComponents
        for element = 1 : numConnected
            localNode = connectedElements(element,2);
            values(element) = PK2(element,nGradientComponents*(localNode-1)+component,load);
        end
        storePK2(load,component) = mean(values);
    end

           
end    
    
fig = figure;
set(fig,'Name','Stress vs Stretch (XX Component)','NumberTitle','off')
plot(storeF(:,1),storePK1(:,1),'-o');
xlabel('\lambda_{1}')
ylabel('P_{xx}  [MPa]')

fig = figure;
set(fig,'Name','Stress vs Stretch (YY Component)','NumberTitle','off')
plot(storeF(:,2),storePK1(:,2),'-o');
xlabel('\lambda_{y}')
ylabel('P_{yy}  [MPa]')

fig = figure;
hold on
set(fig,'Name','Tensile Stress vs Stretch (2nd Piola Kirchhoff)','NumberTitle','off')
plot(0.5*(storeF(:,1).^2-1),storePK2(:,1),'-o');
plot(0.5*(storeF(:,2).^2-1),storePK2(:,2),'-x');
xlabel('E_{xx}, E_{yy}')
ylabel('S_{xx}, S_{yy} [MPa]')
hold off

fig = figure;
set(fig,'Name','Lateral Stretch','NumberTitle','off')
plot(storeF(:,1),storeF(:,2),'-o');
xlabel('\lambda_{1}')
ylabel('\lambda_{2}')

fig = figure;
set(fig,'Name','Volume Change','NumberTitle','off')
plot(storeF(:,1),storeF(:,1).*storeF(:,2),'-o');
xlabel('\lambda_{1}')
ylabel('J')

fprintf('\n   Max lambda1 = %.2f',max(storeF(:,1)));



%% CONCLUDE THE SCRIPT
fprintf('\n');
fprintf('\n   ---------- PROGRAM COMPLETED ----------');
fprintf('\n');
