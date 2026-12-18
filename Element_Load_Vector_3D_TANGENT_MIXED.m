function Pe = Element_Load_Vector_3D_TANGENT_MIXED (q,elCoords_X,theta,model_data)

% This script generates the element load vector at the displacement field
% given by Q for a 3D brick element. This is a nonlinear relationship. The 
% integral is determined using Gaussian integration

% Author:   Daniel O'Shea
% Created:  31 August 2023

% INPUTS:
% q = local displacement vector
% elCoords = nodal cordinates for local nodes
% theta = material orientation
% Lambda = Lambda material tensor (flattened) - material coordinates
% Mu = Mu material tensor (flattened) - material coordinates

% OUTPUTS:
% Pe = element load vector

%% ---------------------------------------------------------------------------

ndsPerElem = 8;
dofN = 3;
phi = deg2rad(theta);
I = eye(3);

% Global Element Constitutive Law
% [~,~,T,~,~] = Transform2(phi);
% Lambda = inv(T) * Lambda * T ;
% Mu     = inv(T) *   Mu   * T ;

%% Updated coordinates:

Qmat = reshape(q',[3,8]).';
elCoords_x = elCoords_X + Qmat;

%% Gaussian Integration

% Retrieve Gauss points
[int_point_1,int_weight_1] = GaussPoints(1);
[int_point_2,int_weight_2] = GaussPoints(2);

% Initialise K matrices
Pp = 0;
Kpt = 0; 

% Solve for theta for element
for i = 1:numel(int_point_1)
    xi = int_point_1(i);
   
    for j = 1:numel(int_point_1)
        eta = int_point_1(j);
        
        for k = 1:numel(int_point_1)
            mu = int_point_1(k);
            
            % Shape functions for p and theta
            Np = 1;
            Nt = 1;

            % Shape function derivatives (Natural Coords) - BMATRIX:
            R = 1/8.*[-(1-eta)*(1-mu) (1-eta)*(1-mu) (1+eta)*(1-mu) -(1+eta)*(1-mu) -(1-eta)*(1+mu) (1-eta)*(1+mu) (1+eta)*(1+mu) -(1+eta)*(1+mu);...
               -(1-xi)*(1-mu) -(1+xi)*(1-mu) (1+xi)*(1-mu) (1-xi)*(1-mu) -(1-xi)*(1+mu) -(1+xi)*(1+mu) (1+xi)*(1+mu) (1-xi)*(1+mu);...
               -(1-xi)*(1-eta) -(1+xi)*(1-eta) -(1+xi)*(1+eta) -(1-xi)*(1+eta) (1-xi)*(1-eta) (1+xi)*(1-eta) (1+xi)*(1+eta) (1-xi)*(1+eta)];

            JX = R * elCoords_X;
            dNX = inv(JX)*R;
            BX = B_Matrix_3D(dNX);

            % Displacement Gradient Tensor
            GradU = V2M(BX * q);

            % Deformation gradient vector
            F = GradU + I;
            J = det(F);
            
            % Calculate Kpt, Pp
            weight = int_weight_1(i) * int_weight_1(j) * int_weight_1(k);
            Kpt = Kpt + weight .* (Nt.'*Np * det(JX)) ;
            Pp = Pp + weight .* (Np.' * J .* det(JX)) ;
        
        end
    end
end

% Partial solution of theta for element:
tvec = Kpt\Pp;

% Initialise K and B matrices
Pe  = zeros(ndsPerElem*dofN,1); 

for i = 1:numel(int_point_2)
    xi = int_point_2(i);
   
    for j = 1:numel(int_point_2)
        eta = int_point_2(j);
        
        for k = 1:numel(int_point_2)
            mu = int_point_2(k);
        
            % Shape functions for p and theta
            Np = 1;
            Nt = 1;
            theta = Nt*tvec;

            % Shape function derivatives (Natural Coords) - BMATRIX:
            R = 1/8.*[-(1-eta)*(1-mu) (1-eta)*(1-mu) (1+eta)*(1-mu) -(1+eta)*(1-mu) -(1-eta)*(1+mu) (1-eta)*(1+mu) (1+eta)*(1+mu) -(1+eta)*(1+mu);...
               -(1-xi)*(1-mu) -(1+xi)*(1-mu) (1+xi)*(1-mu) (1-xi)*(1-mu) -(1-xi)*(1+mu) -(1+xi)*(1+mu) (1+xi)*(1+mu) (1-xi)*(1+mu);...
               -(1-xi)*(1-eta) -(1+xi)*(1-eta) -(1+xi)*(1+eta) -(1-xi)*(1+eta) (1-xi)*(1-eta) (1+xi)*(1-eta) (1+xi)*(1+eta) (1-xi)*(1+eta)];

            Jx =  R * elCoords_x;
            dNx = inv(Jx) * R;
            Bx = Bs_Matrix_3D(dNx);

            JX = R * elCoords_X;
            dNX = inv(JX) * R;
            BX = B_Matrix_3D(dNX);

            % Displacement Gradient Tensor
            GradU = V2M(BX * q);

            % Deformation gradient vector
            F = GradU + I;
            J = det(F);
            F_mod = (theta / J)^(1/3)*F;

            % Get PK2 stress tensor, and tangent stiffness tensor           
            [S_mod, ~] = Get_S_CC(F, model_data);
            
            % Get Cauchy stress tensor and current config elasticity tensor
            tau_mod = F_mod*S_mod*F_mod.';
            sigma = theta*tau_mod;
        
            % Load vector at a point
            P = Bx .' * M2V(sigma) .* theta .* det(JX);
        
            % Update Gaussian sum (integral)
            Pe = Pe + (int_weight_2(i) * int_weight_2(j) * int_weight_2(k)) .* P;
            
        end

    end
   
end

