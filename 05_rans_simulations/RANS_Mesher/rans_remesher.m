clear;
clc;
close all;

%% INPUT FILES

meshFile = 'mesh_euler.su2';
flowFile = 'flow.csv';
cfgFile = 'rans_mesh.cfg';
outputFile = 'mesh_rans.su2';

C = readConfig(cfgFile);

c = C.CHORD;
r = C.BL_GROWTH_RATIO;

%% 1. READ THE EULER MESH AND SOLUTION

disp('1. Reading the Euler mesh and solution');

[P,T,wall,far] = readMesh(meshFile);

F = readtable(flowFile,'VariableNamingRule','preserve');

XY = [F.('Points:0'), F.('Points:1')];

assert(size(XY,1)==size(P,1),'Different point counts.');
[found,id] = ismember(P,XY,'rows');
if ~all(found)
    % The CSV may store single-precision coordinates. Keep the mesh in double.
    missing = ~found;
    [found(missing),id(missing)] = ismember(double(single(P(missing,:))),XY,'rows');
end
assert(all(found),'CSV and mesh coordinates do not match.');
assert(numel(unique(id))==size(P,1),'Duplicate point matching.');

TR = triangulation(T,P);

%% 2. DIMENSIONALIZE THE EULER SOLUTION

disp('2. Dimensionalizing the Euler solution');

gamma = C.GAMMA;
R = C.GAS_CONSTANT;
Pr = C.PRANDTL;

Tinf = C.FREESTREAM_TEMPERATURE;
Minf = C.MACH_NUMBER;
Reinf = C.REYNOLDS;

Uinf = Minf*sqrt(gamma*R*Tinf);

muinf = viscosity(Tinf,C);

rhoinf = Reinf*muinf/(Uinf*c);

pinf = rhoinf*R*Tinf;

p = F.Pressure(id)*pinf;
Te = F.Temperature(id)*Tinf;
M = F.Mach(id);
Cp = F.Pressure_Coefficient(id);

U = M.*sqrt(gamma*R*Te);

%% 3. EXTRACT THE AIRFOIL SURFACES

disp('3. Extracting the airfoil surfaces');

w = unique(wall(:));

[~,i] = min(P(w,1));
LE = w(i);

[~,i] = max(P(w,1));
TE = w(i);

upper = unique([w(P(w,2)>0);LE;TE]);
lower = unique([w(P(w,2)<0);LE;TE]);

[~,i] = sort(P(upper,1));
upper = upper(i);

[~,i] = sort(P(lower,1));
lower = lower(i);

surface = {upper,lower};

side = [1,-1];

S = cell(2,1);

for j = 1:2

    A = P(surface{j},:);

    S{j} = [0;cumsum(vecnorm(diff(A),2,2))];

end

%% 4. DETECT AND TRACK THE SHOCKS

disp('4. Detecting the shocks');

shock = cell(2,1);

for j = 1:2

    ids = surface{j};

    x = P(ids,1);
    y = P(ids,2);

    g = diff(Cp(ids))./(diff(x)/c);

    g(M(ids(1:end-1))<=1) = -inf;
    g(~isfinite(g)) = -inf;

    [gmax,k] = max(g);

    shock{j} = zeros(0,2);

    if gmax < C.SHOCK_GRADIENT_THRESHOLD
        continue;
    end

    x0 = (x(k)+x(k+1))/2;
    y0 = (y(k)+y(k+1))/2;

    shock{j} = [x0,y0];

    width = C.SHOCK_WINDOW_RATIO*c;

    dx = C.SHOCK_DX_RATIO*c;
    dy = C.SHOCK_DY_RATIO*c;

    xs = (x0-width/2:dx:x0+width/2)';

    ys = y0;

    while true

        ys = ys+side(j)*dy;

        A = [xs,ys*ones(size(xs))];

        [it,b] = pointLocation(TR,A);

        good = ~isnan(it);

        if sum(good)<2
            break;
        end

        cp = nan(size(xs));

        nodes = T(it(good),:);

        cp(good) = sum(b(good,:).*Cp(nodes),2);

        g = diff(cp)./(diff(xs)/c);

        g(~isfinite(g)) = -inf;

        [gmax,k] = max(g);

        if gmax < C.SHOCK_GRADIENT_THRESHOLD
            break;
        end

        if k==1 || k==length(g)
            break;
        end

        shock{j}(end+1,:) = ...
            [(xs(k)+xs(k+1))/2,ys];

    end

end

%% 5. ESTIMATE THE STAGNATION POINT

wallID = [upper;lower];

wallS = [S{1};-S{2}];

nose = find(P(wallID,1)<=0.1*c);

[~,i] = min(U(wallID(nose)));

s0 = wallS(nose(i));

%% 6. SIZE THE BOUNDARY LAYER

disp('5. Sizing the boundary layer');

h1 = inf;
H = 0;

delta = cell(2,1);
deltaDesign = cell(2,1);
hLocal = cell(2,1);

for j = 1:2

    ids = surface{j};

    s = abs(side(j)*S{j}-s0);

    % Walz relation

    Tw = Te(ids).*(1+Pr^(1/3)*(gamma-1)/2.*M(ids).^2);

    % Wall properties

    rhoW = p(ids)./(R*Tw);

    muW = viscosity(Tw,C);

    nuW = muW./rhoW;

    % Eckert reference temperature

    Tstar = 0.72*Tw+0.28*Te(ids);

    rhoStar = p(ids)./(R*Tstar);

    muStar = viscosity(Tstar,C);

    Re = rhoStar.*U(ids).*s./muStar;

    % Skin friction

    good = Re>0 & U(ids)>0;

    Cf = nan(size(Re));

    Cf(good) = 0.0592./Re(good).^0.2;

    utau = U(ids).*sqrt(rhoStar.*Cf./(2*rhoW));

    % First cell height

    hLocal{j} = C.YPLUS_TARGET*nuW./utau;

    valid = Re>=5e5 & Re<=1e7 ...
        & isfinite(hLocal{j}) & hLocal{j}>0;

    if any(valid)
        h1 = min(h1,min(hLocal{j}(valid)));
    end

    % Physical boundary layer thickness

    delta{j} = zeros(size(Re));

    delta{j}(good) = 0.37*s(good)./Re(good).^0.2;

    deltaDesign{j} = delta{j};

    % Shock safety factor

    if ~isempty(shock{j})

        downstream = P(ids,1)>=shock{j}(1,1);

        deltaDesign{j}(downstream) = ...
            C.BL_SHOCK_FACTOR*delta{j}(downstream);

    end

    H = max(H,2*max(deltaDesign{j}));

end

assert(isfinite(h1) && h1>0 && H>0,...
    'Invalid boundary layer dimensions.');

% Number of layers

N = ceil(log(1+H*(r-1)/h1)/log(r));

% Normal cell heights

h = h1*r.^(0:N-1);

% Normal node positions

d = [0,cumsum(h)];

Hreal = d(end);

hN = h(end);

fprintf('First cell height = %.6e m\n',h1);
fprintf('Target thickness  = %.6f m\n',H);
fprintf('Actual thickness  = %.6f m\n',Hreal);
fprintf('Number of layers  = %d\n',N);

%% 7. REDISCRETIZE THE NACA AIRFOIL

disp('6. Rediscretizing the airfoil');

t = C.THICKNESS_RATIO;

a4 = C.TRAILING_EDGE_COEFFICIENT;

% Use z = sqrt(x/c) to avoid the leading edge singularity

z = linspace(0,1,20001)';

x = c*z.^2;

y = 5*t*c*( ...
    0.2969*z ...
    -0.1260*z.^2 ...
    -0.3516*z.^4 ...
    +0.2843*z.^6 ...
    +a4*z.^8);

s = [0;cumsum(hypot(diff(x),diff(y)))];

W = cell(2,1);
Normal = cell(2,1);

for j = 1:2

    limits = [0,c];

    sizes = C.WALL_SIZE_RATIO*c;

    if ~isempty(shock{j})

        A = shock{j};

        A = A(abs(A(:,2)-A(1,2))<=Hreal,:);

        xa = min(A(:,1))-C.SHOCK_UPSTREAM_RATIO*c;

        xb = max(A(:,1))+C.SHOCK_DOWNSTREAM_RATIO*c;

        xa = max(0,xa);
        xb = min(c,xb);

        limits = [0,xa,xb,c];

        sizes = c*[C.WALL_SIZE_RATIO,...
                   C.SHOCK_WALL_SIZE_RATIO,...
                   C.WALL_SIZE_RATIO];

    end

    sw = [];

    for k = 1:length(sizes)

        if limits(k+1)<=limits(k)
            continue;
        end

        sa = interp1(x,s,limits(k));
        sb = interp1(x,s,limits(k+1));

        ns = ceil((sb-sa)/sizes(k));

        v = linspace(sa,sb,ns+1)';

        if ~isempty(sw)
            v(1) = [];
        end

        sw = [sw;v];

    end

    zw = interp1(s,z,sw);

    xw = c*zw.^2;

    yw = 5*t*c*( ...
        0.2969*zw ...
        -0.1260*zw.^2 ...
        -0.3516*zw.^4 ...
        +0.2843*zw.^6 ...
        +a4*zw.^8);

    W{j} = [xw,side(j)*yw];

    W{j}(1,:) = [0,0];
    W{j}(end,:) = [c,0];

    % Analytical tangent components

    dx = 2*zw;

    dy = 5*t*( ...
        0.2969 ...
        -0.2520*zw ...
        -1.4064*zw.^3 ...
        +1.7058*zw.^5 ...
        +8*a4*zw.^7);

    % Outward unit normal

    n = [-dy,side(j)*dx];

    n = n./vecnorm(n,2,2);

    Normal{j} = n;

end

%% 8. BUILD THE QUADRILATERAL BOUNDARY LAYER

disp('7. Building the boundary layer');

PB = zeros(0,2);

QB = zeros(0,4);

TB = zeros(0,3);

I = cell(2,1);

for j = 1:2

    nw = size(W{j},1);

    J = zeros(nw,N+1);

    % Create the nodes of each layer

    for k = 1:N+1

        A = W{j}+d(k)*Normal{j};

        J(:,k) = size(PB,1)+(1:nw)';

        PB = [PB;A];

    end

    % Share the leading edge and trailing edge nodes

    if j==2

        J(1,:) = I{1}(1,:);

        J(end,1) = I{1}(end,1);

    end

    % Create the quadrilaterals

    for k = 1:N

        Q = [J(1:end-1,k),...
             J(2:end,k),...
             J(2:end,k+1),...
             J(1:end-1,k+1)];

        QB = [QB;Q];

    end

    I{j} = J;

end

%% 9. BUILD THE TRAILING EDGE FAN

disp('8. Building the trailing edge fan');

te = [c,0];

A = I{1}(end,:);

B = I{2}(end,:);

v1 = Normal{1}(end,:);

v2 = Normal{2}(end,:);

theta1 = atan2(v1(2),v1(1));

theta2 = atan2(v2(2),v2(1));

nf = C.FAN_SUBDIVISIONS;

theta = linspace(theta1,theta2,nf+1)';

J = zeros(nf+1,N+1);

J(:,1) = A(1);

for k = 2:N+1

    J(1,k) = A(k);

    J(end,k) = B(k);

    % Internal fan nodes

    XY = te+d(k)*[cos(theta(2:end-1)),...
                  sin(theta(2:end-1))];

    J(2:end-1,k) = size(PB,1)+(1:nf-1)';

    PB = [PB;XY];

end

% First fan layer: triangles

for i = 1:nf

    TB(end+1,:) = [J(i,1),J(i,2),J(i+1,2)];

end

% Remaining fan layers: quadrilaterals

for k = 2:N

    for i = 1:nf

        QB(end+1,:) = [J(i,k),...
                       J(i+1,k),...
                       J(i+1,k+1),...
                       J(i,k+1)];

    end

end

% Orient all elements counterclockwise

QB = orientCells(PB,QB);

TB = orientCells(PB,TB);

assert(all(cellArea(PB,QB)>0),...
    'Degenerate boundary layer quadrilateral.');

assert(all(cellArea(PB,TB)>0),...
    'Degenerate fan triangle.');

% Check the four corners of each quadrilateral

for k = 1:4

    k2 = mod(k,4)+1;
    k3 = mod(k+1,4)+1;

    u = PB(QB(:,k2),:)-PB(QB(:,k),:);

    v = PB(QB(:,k3),:)-PB(QB(:,k2),:);

    crossProduct = u(:,1).*v(:,2)-u(:,2).*v(:,1);

    assert(all(crossProduct>0),...
        'Folded boundary layer quadrilateral.');

end

% New airfoil boundary

wallNew = [I{1}(1:end-1,1),I{1}(2:end,1);
           I{2}(2:end,1),I{2}(1:end-1,1)];

% Outer boundary layer contour

outer = [I{1}(:,end);
         J(2:end-1,end);
         flipud(I{2}(2:end,end))];

BL = polyshape(PB(outer,1),PB(outer,2));

fprintf('BL quadrilaterals = %d\n',size(QB,1));
fprintf('Fan triangles     = %d\n',size(TB,1));

%% 10. BUILD THE STRUCTURED WAKE

disp('9. Building the wake');

% Transverse wake spacing

deltaTE = min(delta{1}(end),delta{2}(end));

k = find(d(2:end)>=deltaTE/2,1);

if isempty(k)
    k = N;
end

hy = h(k);

ny = ceil(2*Hreal/hy);

yw = linspace(-Hreal,Hreal,ny+1);

% Find the Euler triangles adjacent to the farfield

E1 = sort(T(:,[1,2]),2);
E2 = sort(T(:,[2,3]),2);
E3 = sort(T(:,[3,1]),2);

farSorted = sort(far,2);

touch = ismember(E1,farSorted,'rows') ...
      | ismember(E2,farSorted,'rows') ...
      | ismember(E3,farSorted,'rows');

A = T(touch,:);

L1 = vecnorm(P(A(:,1),:)-P(A(:,2),:),2,2);

L2 = vecnorm(P(A(:,2),:)-P(A(:,3),:),2,2);

L3 = vecnorm(P(A(:,3),:)-P(A(:,1),:),2,2);

Hmax = max([L1;L2;L3]);

% Longitudinal wake spacing

Lwake = C.WAKE_LENGTH_RATIO*c;

xw = 0;

hx = hN;

while xw(end)<Lwake

    xw(end+1) = min(xw(end)+hx,Lwake);

    hx = min(hx*r,Hmax);

end

% Cartesian grid

[X,Y] = meshgrid(xw,yw);

alpha = C.AOA_DEG*pi/180;

x = c+X*cos(alpha)-Y*sin(alpha);

y = X*sin(alpha)+Y*cos(alpha);

PW = [x(:),y(:)];

J = reshape(1:numel(X),size(X));

QW = zeros(0,4);

for k = 1:length(xw)-1

    Q = [J(1:end-1,k),...
         J(1:end-1,k+1),...
         J(2:end,k+1),...
         J(2:end,k)];

    QW = [QW;Q];

end

% Remove wake cells intersecting the boundary layer

remove = intersectCells(PW,QW,BL);

QW(remove,:) = [];

% Keep the exposed wake edges in the outline used for cavity extraction.
Wake = polyshape();
if ~isempty(QW)
    E = freeEdges(zeros(0,3),QW);
    Wake = edgePolygon(PW,E);
end

fprintf('Wake quadrilaterals = %d\n',size(QW,1));

%% 11. REMOVE THE EULER TRIANGLES

disp('10. Extracting the Euler cavity');

region = union(BL,Wake);

remove = intersectCells(P,T,region);

% Remove triangles touching the original airfoil

remove = remove | any(ismember(T,w),2);

% Remove additional neighbouring layers

NB = neighbors(TR);

for k = 1:C.CAVITY_EXTRA_LAYERS

    ids = NB(remove,:);

    ids = ids(~isnan(ids));

    remove(ids) = true;

end

assert(~any(remove & touch),...
    'The cavity reaches the farfield.');

TK = T(~remove,:);

fprintf('Removed Euler triangles = %d\n',sum(remove));

%% 12. COMBINE THE EXISTING MESHES

disp('11. Combining the meshes');

V = [P;PB;PW];

offsetBL = size(P,1);

offsetWake = size(P,1)+size(PB,1);

QB = QB+offsetBL;

TB = TB+offsetBL;

QW = QW+offsetWake;

wallNew = wallNew+offsetBL;

% Merge identical points

[V,~,map] = unique(V,'rows');

TK = map(TK);

TB = map(TB);

QB = map(QB);

QW = map(QW);

wallNew = map(wallNew);

farNew = map(far);

%% 13. CONSTRAINED DELAUNAY TRIANGULATION

disp('12. Triangulating the transition region');

% The exposed edges, excluding the two physical markers, bound the gap.
E = freeEdges([TK;TB],[QB;QW]);
E = setdiff(E,sort([wallNew;farNew],2),'rows');
ids = unique(E(:));
[~,constraints] = ismember(E,ids);
DT = delaunayTriangulation(V(ids,:),constraints);
TT = ids(DT.ConnectivityList(isInterior(DT),:));
TT = orientCells(V,TT);

%% 14. ASSEMBLE THE FINAL MESH

disp('13. Assembling the final mesh');

TF = [TK;TB;TT];

QF = [QB;QW];

% Check cell areas

assert(all(cellArea(V,TF)>0),'Invalid triangle.');

assert(all(cellArea(V,QF)>0),'Invalid quadrilateral.');

% Check mesh conformity

[E,count] = freeEdges(TF,QF);

expected = sort([wallNew;farNew],2);

assert(all(count<=2),'Non-manifold mesh.');

assert(isequal(sortrows(E),sortrows(expected)),...
    'The mesh contains holes or non-conformal edges.');

% Remove unused points

used = unique([TF(:);QF(:)]);

map = zeros(size(V,1),1);

map(used) = 1:length(used);

VF = V(used,:);

TF = map(TF);

QF = map(QF);

wallFinal = map(wallNew);

farFinal = map(farNew);

%% 15. EXPORT THE SU2 MESH

disp('14. Writing the SU2 mesh');

writeMesh(outputFile,VF,TF,QF,wallFinal,farFinal);

fprintf('\n');
fprintf('Points         : %d\n',size(VF,1));
fprintf('Triangles      : %d\n',size(TF,1));
fprintf('Quadrilaterals : %d\n',size(QF,1));
fprintf('Total elements : %d\n',size(TF,1)+size(QF,1));

fprintf('\nMesh written to %s\n',outputFile);

%% 16. DISPLAY THE RESULTS

if strcmpi(C.PLOT_MESH,'YES')

    gray = [0.36,0.40,0.46];
    green = [0.02,0.40,0.25];
    blue = [0.08,0.25,0.70];
    red = [0.78,0.16,0.20];
    orange = [0.83,0.38,0.10];
    cavityView = [-0.3,1+C.WAKE_LENGTH_RATIO+0.3,-0.5,0.5];

    % Figure 1: Euler mesh and shocks

    figure('WindowStyle','docked','Color','w');
    hold on;

    drawMesh(P/c,{T},gray,[-0.2,1.3,-0.3,0.3]);

    for j = 1:2

        A = shock{j};

        if ~isempty(A)
            plot(A(:,1)/c,A(:,2)/c,'-','Color',red,'LineWidth',1.5);
        end

    end

    title('Euler mesh and detected shocks');

    % Figure 2: Boundary layer dimensions

    figure('WindowStyle','docked','Color','w');

    subplot(2,1,1);
    hold on;
    grid on;

    plot(P(upper,1)/c,hLocal{1},'Color',blue,'LineWidth',1.2);
    plot(P(lower,1)/c,hLocal{2},'Color',red,'LineWidth',1.2);

    yline(h1,'k--','LineWidth',1.2);

    set(gca,'YScale','log','FontSize',11,'TickDir','out');

    xlabel('x/c');
    ylabel('First cell height [m]');

    legend({'Upper','Lower','Selected'});

    subplot(2,1,2);
    hold on;
    grid on;

    plot(P(upper,1)/c,delta{1},'Color',blue,'LineWidth',1.2);
    plot(P(lower,1)/c,delta{2},'Color',red,'LineWidth',1.2);

    plot(P(upper,1)/c,deltaDesign{1},'--','Color',blue,'LineWidth',1.2);
    plot(P(lower,1)/c,deltaDesign{2},'--','Color',red,'LineWidth',1.2);

    yline(Hreal,'k--','LineWidth',1.2);
    set(gca,'FontSize',11,'TickDir','out');

    xlabel('x/c');
    ylabel('Thickness [m]');

    legend('Upper physical','Lower physical',...
           'Upper corrected','Lower corrected',...
           'Mesh thickness');

    % Figure 3: Boundary layer

    figure('WindowStyle','docked','Color','w');
    drawMesh(V/c,{QB,TB},[green;green]);

    title('Boundary layer and trailing edge fan');

    % Figure 4: Boundary layer and wake

    figure('WindowStyle','docked','Color','w');
    drawMesh(V/c,{QB,TB,QW},[green;green;blue]);

    title('Boundary layer and wake');

    % Figure 5: Euler cavity

    figure('WindowStyle','docked','Color','w');
    drawMesh(P/c,{T(~remove,:),T(remove,:)},[gray;red],cavityView);

    title('Euler cavity (removed cells in red)');

    % Figure 6: Final mesh

    figure('WindowStyle','docked','Color','w');
    drawMesh(V/c,{TK,TT,TB,QB,QW},[gray;orange;green;green;blue],cavityView);

    title('Final hybrid RANS mesh');

    % The image uses one graphic object. Add line samples for its color key.
    hold on;
    legendColors = [gray;green;blue;orange];
    legendLines = gobjects(4,1);
    for j = 1:4
        legendLines(j) = plot(nan,nan,'-','Color',legendColors(j,:),'LineWidth',2);
    end
    legend(legendLines,{'Retained Euler','Boundary layer and fan','Wake','Transition'},...
        'Location','southoutside','Orientation','horizontal');

end

%% LOCAL FUNCTIONS

% ======================================================================
% READ THE CONFIGURATION FILE
% ======================================================================

function C = readConfig(file)

L = readlines(file);

for i = 1:length(L)

    line = char(L(i));

    k = strfind(line,'%');

    if ~isempty(k)
        line = line(1:k(1)-1);
    end

    k = strfind(line,'=');

    if isempty(k)
        continue;
    end

    key = strtrim(line(1:k(1)-1));

    value = strtrim(line(k(1)+1:end));

    number = str2double(value);

    if isnan(number)

        C.(key) = value;

    else

        C.(key) = number;

    end

end

end

% ======================================================================
% SUTHERLAND LAW
% ======================================================================

function mu = viscosity(T,C)

mu = C.MU_REF*(T/C.T_REF).^1.5 ...
    .*(C.T_REF+C.SUTHERLAND_CONSTANT) ...
    ./(T+C.SUTHERLAND_CONSTANT);

end

% ======================================================================
% CALCULATE SIGNED CELL AREAS
% ======================================================================

function A = cellArea(P,T)

A = zeros(size(T,1),1);

for k = 2:size(T,2)-1

    u = P(T(:,k),:)-P(T(:,1),:);

    v = P(T(:,k+1),:)-P(T(:,1),:);

    A = A+(u(:,1).*v(:,2)-u(:,2).*v(:,1))/2;

end

end

% ======================================================================
% ORIENT CELLS COUNTERCLOCKWISE
% ======================================================================

function T = orientCells(P,T)

A = cellArea(P,T);

bad = A<0;

T(bad,:) = T(bad,end:-1:1);

end

% ======================================================================
% FIND CELLS INTERSECTING A POLYGON
% ======================================================================

function hit = intersectCells(P,T,shape)

hit = false(size(T,1),1);

if isempty(T) || isempty(shape.Vertices)
    return;
end

% First check the cell vertices

inside = isinterior(shape,P(:,1),P(:,2));

hit = any(inside(T),2);

% Polygon bounding box

V = shape.Vertices;

V = V(~isnan(V(:,1)),:);

xmin = min(V(:,1));
xmax = max(V(:,1));

ymin = min(V(:,2));
ymax = max(V(:,2));

% Check cells near the polygon

for i = 1:size(T,1)

    if hit(i)
        continue;
    end

    A = P(T(i,:),:);

    if max(A(:,1))<xmin || min(A(:,1))>xmax
        continue;
    end

    if max(A(:,2))<ymin || min(A(:,2))>ymax
        continue;
    end

    cellPolygon = polyshape(A(:,1),A(:,2));

    hit(i) = overlaps(cellPolygon,shape);

end

end

% ======================================================================
% EXTRACT FREE EDGES
% ======================================================================

function [E,count] = freeEdges(T,Q)

E = [T(:,[1,2]);
     T(:,[2,3]);
     T(:,[3,1]);
     Q(:,[1,2]);
     Q(:,[2,3]);
     Q(:,[3,4]);
     Q(:,[4,1])];

E = sort(E,2);

[E,~,id] = unique(E,'rows');

count = accumarray(id,1);

E = E(count==1,:);

end

% ======================================================================
% BUILD A POLYGON FROM BOUNDARY EDGES
% ======================================================================

function shape = edgePolygon(P,E)

X = [];
Y = [];

while ~isempty(E)

    loop = E(1,:);

    E(1,:) = [];

    while loop(end)~=loop(1)

        last = loop(end);

        i = find(E(:,1)==last | E(:,2)==last,1);

        assert(~isempty(i),'Open polygon boundary.');

        if E(i,1)==last

            next = E(i,2);

        else

            next = E(i,1);

        end

        loop(end+1) = next;

        E(i,:) = [];

    end

    if ~isempty(X)

        X = [X;nan];
        Y = [Y;nan];

    end

    X = [X;P(loop(1:end-1),1)];

    Y = [Y;P(loop(1:end-1),2)];

end

shape = polyshape(X,Y,'KeepCollinearPoints',true);

end

% ======================================================================
% DISPLAY MESH ELEMENTS
% ======================================================================

function drawMesh(P,cells,colors,view)

if nargin<4
    ids = [];
    for j = 1:numel(cells)
        ids = [ids;cells{j}(:)];
    end
    lower = min(P(ids,:),[],1);
    upper = max(P(ids,:),[],1);
    padding = 0.03*(upper-lower);
    view = [lower(1)-padding(1),upper(1)+padding(1),...
            lower(2)-padding(2),upper(2)+padding(2)];
end

% Draw at twice the display resolution so the lines can be smoothed on the CPU.
width = 2400;
height = 960;
pixels = round(1+(P-view([1,3]))./[view(2)-view(1),view(4)-view(3)] ...
    .*[width-1,height-1]);
bitmap = zeros(height,width,'uint8');

for j = 1:numel(cells)
    T = cells{j};
    edges = zeros(0,2);
    for k = 1:size(T,2)
        edges = [edges;T(:,[k,mod(k,size(T,2))+1])];
    end
    edges = unique(sort(edges,2),'rows');
    a = pixels(edges(:,1),:);
    b = pixels(edges(:,2),:);
    visible = max(a(:,1),b(:,1))>=1 & min(a(:,1),b(:,1))<=width ...
            & max(a(:,2),b(:,2))>=1 & min(a(:,2),b(:,2))<=height;
    a = a(visible,:);
    b = b(visible,:);

    % Step along the longer pixel axis and stay within the image bounds.
    for k = 1:size(a,1)
        dx = b(k,1)-a(k,1);
        dy = b(k,2)-a(k,2);
        if abs(dx)>=abs(dy) && dx~=0
            x = max(1,min(a(k,1),b(k,1))):min(width,max(a(k,1),b(k,1)));
            y = round(a(k,2)+(x-a(k,1))*dy/dx);
        elseif dy~=0
            y = max(1,min(a(k,2),b(k,2))):min(height,max(a(k,2),b(k,2)));
            x = round(a(k,1)+(y-a(k,2))*dx/dy);
        else
            x = a(k,1);
            y = a(k,2);
        end
        inside = x>=1 & x<=width & y>=1 & y<=height;
        bitmap(y(inside)+(x(inside)-1)*height) = j;
    end
end

% Average each 2-by-2 block while keeping the display image indexed.
topLeft = bitmap(1:2:end,1:2:end);
bottomLeft = bitmap(2:2:end,1:2:end);
topRight = bitmap(1:2:end,2:2:end);
bottomRight = bitmap(2:2:end,2:2:end);
samples = [topLeft(:),bottomLeft(:),topRight(:),bottomRight(:)];
[combinations,~,pixelID] = unique(sort(samples,2),'rows');
inks = [1,1,1;colors];
palette = zeros(size(combinations,1),3);
for k = 1:4
    palette = palette+inks(double(combinations(:,k))+1,:);
end
displayImage = reshape(uint8(pixelID-1),height/2,width/2);

image('XData',view(1:2),'YData',view(3:4),'CData',displayImage,'CDataMapping','direct');
colormap(gca,palette/4);
set(gca,'YDir','normal','Layer','top','FontSize',11,'TickDir','out');
axis equal;
xlim(view(1:2));
ylim(view(3:4));
xlabel('x/c');
ylabel('y/c');

end

% ======================================================================
% READ A SU2 MESH
% ======================================================================

function [P,T,wall,far] = readMesh(file)

L = strtrim(readlines(file));

% Read triangles

i = find(startsWith(L,'NELEM'),1);

n = sscanf(char(extractAfter(L(i),'=')),'%d',1);

T = zeros(n,3);

for k = 1:n

    v = sscanf(char(L(i+k)),'%d');

    assert(v(1)==5,'Expected triangular Euler mesh.');

    T(k,:) = v(2:4)'+1;

end

% Read points

i = find(startsWith(L,'NPOIN'),1);

n = sscanf(char(extractAfter(L(i),'=')),'%d',1);

P = zeros(n,2);

for k = 1:n

    v = sscanf(char(L(i+k)),'%f');

    P(k,:) = v(1:2)';

    if length(v)>=3
        assert(v(3)==k-1,'Non-sequential point IDs.');
    end

end

% Read boundary markers

wall = zeros(0,2);

far = zeros(0,2);

markers = find(startsWith(L,'MARKER_TAG'));

for j = 1:length(markers)

    i = markers(j);

    name = strtrim(extractAfter(L(i),'='));

    n = sscanf(char(extractAfter(L(i+1),'=')),'%d',1);

    E = zeros(n,2);

    for k = 1:n

        v = sscanf(char(L(i+1+k)),'%d');

        E(k,:) = v(2:3)'+1;

    end

    if strcmpi(name,'airfoil')

        wall = E;

    elseif strcmpi(name,'farfield')

        far = E;

    end

end

assert(~isempty(wall) && ~isempty(far),...
    'Missing airfoil or farfield marker.');

T = orientCells(P,T);

end

% ======================================================================
% WRITE A HYBRID SU2 MESH
% ======================================================================

function writeMesh(file,P,T,Q,wall,far)

f = fopen(file,'w');

fprintf(f,'NDIME= 2\n');

fprintf(f,'NELEM= %d\n',size(T,1)+size(Q,1));

% Triangles

for i = 1:size(T,1)

    fprintf(f,'5 %d %d %d %d\n',T(i,:)-1,i-1);

end

% Quadrilaterals

for i = 1:size(Q,1)

    fprintf(f,'9 %d %d %d %d %d\n',...
        Q(i,:)-1,size(T,1)+i-1);

end

% Points

fprintf(f,'NPOIN= %d\n',size(P,1));

for i = 1:size(P,1)

    fprintf(f,'%.17g %.17g %d\n',P(i,:),i-1);

end

% Airfoil marker

fprintf(f,'NMARK= 2\n');

fprintf(f,'MARKER_TAG= airfoil\n');

fprintf(f,'MARKER_ELEMS= %d\n',size(wall,1));

for i = 1:size(wall,1)

    fprintf(f,'3 %d %d\n',wall(i,:)-1);

end

% Farfield marker

fprintf(f,'MARKER_TAG= farfield\n');

fprintf(f,'MARKER_ELEMS= %d\n',size(far,1));

for i = 1:size(far,1)

    fprintf(f,'3 %d %d\n',far(i,:)-1);

end

fclose(f);

end
