function [lambda, V, A] = laplacian_single(varargin)
%LAPLACIAN_SINGLE  Sparse negative Laplacian in 1D/2D/3D using SINGLE precision.
%
%  This is a drop-in alternative to laplacian.m that constructs the Laplacian
%  matrix A as a sparse SINGLE matrix (and returns lambda, V as SINGLE when
%  requested), reducing memory usage compared to sparse DOUBLE.
%
%  Usage is the same as the original:
%    [~,~,A] = laplacian_single(N)
%    [~,~,A] = laplacian_single(N,B)
%    lambda  = laplacian_single(N,B,M)   (exact-formula eigenvalues)
%    [lambda,V,A] = laplacian_single(N,B,M)
%
%  Notes:
%   - Sparse index data (row/col pointers) are stored as integers internally
%     by MATLAB and are not affected by single vs double. Only the VALUES are
%     reduced from 8 bytes to 4 bytes each.
%   - If you request eigenvectors V, that is a dense matrix and can dominate
%     memory regardless of precision.
%
%  Based on BLOPEX laplacian.m (Smith/Knyazev, 2010-2011), rewritten to keep
%  large numeric arrays in single precision.

tic

% ----------------------------
% Input/Output handling
% ----------------------------
if nargin > 3
    error('BLOPEX:laplacian:TooManyInputs','%s','Too many input arguments.');
elseif nargin == 0
    error('BLOPEX:laplacian:NoInputArguments','%s','Must have at least one input argument.');
end
if nargout > 3
    error('BLOPEX:laplacian:TooManyOutputs','%s','Maximum number of outputs is 3.');
end

u = varargin{1};
dim2 = size(u);
if dim2(1) ~= 1
    error('BLOPEX:laplacian:WrongVectorOfGridPoints','%s','Number of grid points must be in a row vector.')
end
if dim2(2) > 3
    error('BLOPEX:laplacian:WrongNumberOfGridPoints','%s','Number of grid points must be a 1, 2, or 3')
end
dim = dim2(2); clear dim2;

uint = round(u);
if any(uint ~= u)
    warning('BLOPEX:laplacian:NonIntegerGridSize','%s','Grid sizes must be integers. Rounding...');
    u = uint;
end
if any(u <= 0)
    error('BLOPEX:laplacian:NonIntegerGridSize','%s','Grid sizes must be positive.');
end

% Boundary conditions B (default: Dirichlet in every direction)
B = [];
m = 0;

if nargin >= 2
    if iscell(varargin{2})
        B = varargin{2};
    else
        m = varargin{2};
    end
end
if nargin == 3
    if isempty(B)
        B = [];
        m = varargin{2};
    else
        m = varargin{3};
    end
end

if isempty(B)
    B = repmat({'DD'}, 1, dim);
end

% Validate B
bdryerr = 0;
if ~iscell(B) || numel(B) ~= dim
    bdryerr = 1;
else
    for i = 1:dim
        if ischar(B{i})
            if numel(B{i}) == 1
                if B{i}(1) == 'P'
                    continue
                else
                    bdryerr = 1;
                end
            elseif numel(B{i}) == 2
                if ~any(B{i}(1) == ['D','N']) || ~any(B{i}(2) == ['D','N'])
                    bdryerr = 1;
                end
            else
                bdryerr = 1;
            end
        else
            bdryerr = 1;
        end
    end
end
if bdryerr == 1
    error('BLOPEX:laplacian:InvalidBdryConds',...
        '%s','Boundary conditions must be a cell of length 3 for 3D, 2 for 2D, 1 for 1D, with values ''DD'', ''DN'', ''ND'', ''NN'', or ''P''.');
end

% Encode boundary conditions into BB:
% 1 = Dirichlet, 2 = Neumann, 3 = Periodic
BB = ones(1, 2*dim);
for i = 1:dim
    if numel(B{i}) == 1 && B{i}(1) == 'P'
        BB(i) = 3; BB(i+dim) = 3;
    else
        BB(i)     = 1 + (B{i}(1) == 'N');  % left side
        BB(i+dim) = 1 + (B{i}(2) == 'N');  % right side
    end
end

% ----------------------------
% SINGLE-precision constants
% ----------------------------
one  = single(1);
two  = single(2);
four = single(4);
pi_s = single(pi);

% Use a SINGLE copy of u for computations (keep u as integer sizes)
us = single(u);

% ----------------------------
% Compute eigenvalues/eigenvectors (optional)
% ----------------------------
lambda = [];
V = [];

maxeigs = prod(u);

% Component eigenvalues
lambda1 = single([]);
lambda2 = single([]);
lambda3 = single([]);

% Component eigenvectors
V1 = single([]);
V2 = single([]);
V3 = single([]);

if m > 0
    % x-direction
    if (BB(1) == 1) && (BB(1+dim) == 1)
        a1 = (pi_s/two)/(us(1)+one);
        N = single((1:u(1))');
    elseif (BB(1) == 2) && (BB(1+dim) == 2)
        a1 = (pi_s/two)/us(1);
        N = single((0:(u(1)-1))');
    elseif ((BB(1) == 1) && (BB(1+dim) == 2)) || ((BB(1) == 2) && (BB(1+dim) == 1))
        a1 = (pi_s/single(4))/(us(1)+single(0.5));
        N = single(2*(1:u(1))' - 1);
    else
        a1 = pi_s/us(1);
        N = single(floor((1:u(1))/2)');
    end
    lambda1 = four*sin(a1*N).^2;

    % y-direction
    if dim > 1
        if (BB(2) == 1) && (BB(2+dim) == 1)
            a2 = (pi_s/two)/(us(2)+one);
            N = single((1:u(2))');
        elseif (BB(2) == 2) && (BB(2+dim) == 2)
            a2 = (pi_s/two)/us(2);
            N = single((0:(u(2)-1))');
        elseif ((BB(2) == 1) && (BB(2+dim) == 2)) || ((BB(2) == 2) && (BB(2+dim) == 1))
            a2 = (pi_s/single(4))/(us(2)+single(0.5));
            N = single(2*(1:u(2))' - 1);
        else
            a2 = pi_s/us(2);
            N = single(floor((1:u(2))/2)');
        end
        lambda2 = four*sin(a2*N).^2;
    end

    % z-direction
    if dim > 2
        if (BB(3) == 1) && (BB(3+dim) == 1)
            a3 = (pi_s/two)/(us(3)+one);
            N = single((1:u(3))');
        elseif (BB(3) == 2) && (BB(3+dim) == 2)
            a3 = (pi_s/two)/us(3);
            N = single((0:(u(3)-1))');
        elseif ((BB(3) == 1) && (BB(3+dim) == 2)) || ((BB(3) == 2) && (BB(3+dim) == 1))
            a3 = (pi_s/single(4))/(us(3)+single(0.5));
            N = single(2*(1:u(3))' - 1);
        else
            a3 = pi_s/us(3);
            N = single(floor((1:u(3))/2)');
        end
        lambda3 = four*sin(a3*N).^2;
    end

    % Combine eigenvalues and sort
    if dim == 1
        lambda = lambda1;
    elseif dim == 2
        lambda = kron(ones(u(2),1,'single'),lambda1) + kron(lambda2,ones(u(1),1,'single'));
    else
        lambda = kron(ones(u(3),1,'single'), kron(ones(u(2),1,'single'),lambda1)) ...
               + kron(ones(u(3),1,'single'), kron(lambda2,ones(u(1),1,'single'))) ...
               + kron(kron(lambda3,ones(u(2),1,'single')), ones(u(1),1,'single'));
    end

    lambda = sort(lambda,'ascend');

    if m > numel(lambda)
        m = numel(lambda);
    end
    lambda = lambda(1:m);

    % Eigenvectors (optional)
    if nargout > 1
        % Component eigenvectors (orthonormal)
        % Note: these can be very large and dense. Single helps but size still dominates.
        if u(1) > 0
            if (BB(1) == 1) && (BB(1+dim) == 1)
                V1 = sqrt(two/(us(1)+one))*sin(((1:u(1))'*(1:u(1)))*a1);
            elseif (BB(1) == 2) && (BB(1+dim) == 2)
                V1 = sqrt(two/us(1))*cos(((0:(u(1)-1))'*(1:u(1)))*a1);
                V1(1,:) = V1(1,:)/sqrt(two);
            elseif ((BB(1) == 1) && (BB(1+dim) == 2)) || ((BB(1) == 2) && (BB(1+dim) == 1))
                V1 = sqrt(two/(us(1)+single(0.5)))*sin(((2*(1:u(1))'-1)*(1:u(1)))*a1);
            else
                V1 = sqrt(two/us(1))*cos((floor((1:u(1))/2)'*(1:u(1)))*a1);
                V1(1,:) = V1(1,:)/sqrt(two);
                % periodic has repeated modes; later normalization happens in original code
            end
        end

        if dim > 1 && u(2) > 0
            if (BB(2) == 1) && (BB(2+dim) == 1)
                V2 = sqrt(two/(us(2)+one))*sin(((1:u(2))'*(1:u(2)))*a2);
            elseif (BB(2) == 2) && (BB(2+dim) == 2)
                V2 = sqrt(two/us(2))*cos(((0:(u(2)-1))'*(1:u(2)))*a2);
                V2(1,:) = V2(1,:)/sqrt(two);
            elseif ((BB(2) == 1) && (BB(2+dim) == 2)) || ((BB(2) == 2) && (BB(2+dim) == 1))
                V2 = sqrt(two/(us(2)+single(0.5)))*sin(((2*(1:u(2))'-1)*(1:u(2)))*a2);
            else
                V2 = sqrt(two/us(2))*cos((floor((1:u(2))/2)'*(1:u(2)))*a2);
                V2(1,:) = V2(1,:)/sqrt(two);
            end
        end

        if dim > 2 && u(3) > 0
            if (BB(3) == 1) && (BB(3+dim) == 1)
                V3 = sqrt(two/(us(3)+one))*sin(((1:u(3))'*(1:u(3)))*a3);
            elseif (BB(3) == 2) && (BB(3+dim) == 2)
                V3 = sqrt(two/us(3))*cos(((0:(u(3)-1))'*(1:u(3)))*a3);
                V3(1,:) = V3(1,:)/sqrt(two);
            elseif ((BB(3) == 1) && (BB(3+dim) == 2)) || ((BB(3) == 2) && (BB(3+dim) == 1))
                V3 = sqrt(two/(us(3)+single(0.5)))*sin(((2*(1:u(3))'-1)*(1:u(3)))*a3);
            else
                V3 = sqrt(two/us(3))*cos((floor((1:u(3))/2)'*(1:u(3)))*a3);
                V3(1,:) = V3(1,:)/sqrt(two);
            end
        end

        % Build full eigenvectors corresponding to the m smallest eigenvalues.
        % We keep the structure of the original but in SINGLE.
        V = zeros(prod(u), m, 'single');

        % Enumerate candidate indices and match to lambda; for simplicity and memory,
        % use a modest over-generation approach as in the original.
        % (This block is intentionally conservative; for very large grids, avoid requesting V.)
        if dim == 1
            % 1D: eigenvectors are columns of V1 aligned with sorted lambda1
            [~, idx] = sort(lambda1,'ascend');
            V = V1(:, idx(1:m));
        elseif dim == 2
            % 2D: build via Kronecker products
            [L1, I1] = sort(lambda1,'ascend');
            [L2, I2] = sort(lambda2,'ascend');
            % all pairs
            [ii,jj] = ndgrid(1:u(1), 1:u(2)); %#ok<ASGLU>
            % select m smallest from all sums (may be heavy if u large)
            S = kron(ones(u(2),1,'single'),L1) + kron(L2,ones(u(1),1,'single'));
            [~, idx] = sort(S,'ascend');
            idx = idx(1:m);
            p1 = mod(idx-1,u(1)) + 1;
            p2 = floor((idx-1)/u(1)) + 1;
            for k = 1:m
                V(:,k) = kron(V2(:, I2(p2(k))), V1(:, I1(p1(k))));
            end
        else
            % 3D: similar approach (can be heavy). Prefer not requesting V for large u.
            [L1, I1] = sort(lambda1,'ascend');
            [L2, I2] = sort(lambda2,'ascend');
            [L3, I3] = sort(lambda3,'ascend');
            S = kron(ones(u(3),1,'single'), kron(ones(u(2),1,'single'),L1)) ...
              + kron(ones(u(3),1,'single'), kron(L2,ones(u(1),1,'single'))) ...
              + kron(kron(L3,ones(u(2),1,'single')), ones(u(1),1,'single'));
            [~, idx] = sort(S,'ascend');
            idx = idx(1:m);
            p1 = mod(idx-1,u(1)) + 1;
            t  = floor((idx-1)/u(1));
            p2 = mod(t,u(2)) + 1;
            p3 = floor(t/u(2)) + 1;
            for k = 1:m
                V(:,k) = kron(V3(:, I3(p3(k))), kron(V2(:, I2(p2(k))), V1(:, I1(p1(k)))));
            end
        end

        % Warn if (m+1)th eigenvalue is nearly equal to mth (when possible)
        if m < numel(lambda)
            if abs(lambda(m) - lambda(min(m+1,numel(lambda)))) < maxeigs*eps('single')
                warning('BLOPEX:laplacian:NearlyRepeatedEigenvalue',...
                    '(m+1)th eigenvalue is nearly equal to mth.');
            end
        end
    end
end

% ----------------------------
% Build the sparse Laplacian matrix A in SINGLE (optional)
% ----------------------------
A = [];
if nargout > 2
    % 1D component matrices (SINGLE)
    e1 = ones(u(1),1,'single');
    D1x = spdiags([-e1, two*e1, -e1], [-1 0 1], u(1), u(1));

    if dim > 1
        e2 = ones(u(2),1,'single');
        D1y = spdiags([-e2, two*e2, -e2], [-1 0 1], u(2), u(2));
    end
    if dim > 2
        e3 = ones(u(3),1,'single');
        D1z = spdiags([-e3, two*e3, -e3], [-1 0 1], u(3), u(3));
    end

    % Apply boundary conditions (avoid eval; keep SINGLE)
    for i = 1:dim
        if i == 1
            D = D1x; n = u(1);
        elseif i == 2
            D = D1y; n = u(2);
        else
            D = D1z; n = u(3);
        end

        % left boundary
        if BB(i) == 2
            D(1,1) = one; % Neumann
        elseif BB(i) == 3
            % Periodic coupling
            D(1,n) = D(1,n) - one;
            D(n,1) = D(n,1) - one;
        end

        % right boundary
        if BB(i+dim) == 2
            D(n,n) = one; % Neumann
        end

        if i == 1
            D1x = D;
        elseif i == 2
            D1y = D;
        else
            D1z = D;
        end
    end

    % Tensor-sum assembly in SINGLE sparse
    Ix = single(speye(u(1)));
    if dim == 1
        A = D1x;
    elseif dim == 2
        Iy = single(speye(u(2)));
        A = kron(Iy, D1x) + kron(D1y, Ix);
    else
        Iy = single(speye(u(2)));
        Iz = single(speye(u(3)));
        A = kron(Iz, kron(Iy, D1x)) + kron(Iz, kron(D1y, Ix)) + kron(kron(D1z, Iy), Ix);
    end
end

disp('  ')
toc

if ~isempty(V)
    a = whos('V');
    disp(['The eigenvectors take ' num2str(a.bytes) ' bytes'])
end
if ~isempty(A)
    a = whos('A');
    disp(['The Laplacian matrix takes ' num2str(a.bytes) ' bytes'])
end
disp('  ')

end
